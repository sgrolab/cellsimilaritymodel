"""Run each condition of a sweep in batches of cells until its errors are small."""
import contextlib
import io

import numpy as np
from scipy import stats

from las_model.utils.cell import Cell
from las_model.utils.parallel import run_pool


def _compile_kernel():
    """
    Run one cell cycle in this process. That compiles the Gillespie kernel here, so the
    workers forked for each round of batches inherit it rather than each compiling it again.
    """
    with contextlib.redirect_stdout(io.StringIO()):
        cell = Cell(10, 0, np.random.default_rng(0))
        cell.parameterize('single', [1])
        cell.runCycle()


def _standard_error(x):
    """Standard error of the mean of x over its batches, which lie along axis 0."""
    return np.std(x, axis=0, ddof=1) / np.sqrt(len(x))


def _student(n):
    """
    How much wider a 95% interval is when the spread comes from only n batches. The standard
    errors are multiplied by this before they are compared with the tolerances, so that a
    spread that happens to come out small in the first few batches does not stop a condition
    long before it has the batches it needs.
    """
    return stats.t.ppf(0.975, n - 1) / stats.norm.ppf(0.975)


def _summarize(batches, metadata, per_cell):
    """
    The result for one condition from the results of its batches: each key averaged over the
    batches, with the standard error of that mean as '<key>_sem', and the number of batches.

    The LAS is not the average of the LAS of the batches. A ratio of two variances that
    each come from a finite number of cells is biased, however many batches are averaged, so
    'normvar' is computed once from the averaged variances. Its standard error does come
    from the spread of the LAS of the batches.

    Keys named in per_cell hold one value per cell rather than a summary. They are joined
    along their last axis, for the first min_batches batches only: the batches every
    condition has, so that these arrays have the same length for every condition.
    """
    result = {}
    with np.errstate(divide='ignore', invalid='ignore'):   # molecules a circuit lacks give 0/0
        for key in batches[0]:
            if key in per_cell:
                first = batches[:metadata['min_batches']]
                result[key] = np.concatenate([batch[key] for batch in first], axis=-1)
            else:
                x = np.array([batch[key] for batch in batches])
                result[key] = np.mean(x, axis=0)
                result[key + '_sem'] = _standard_error(x)
        vardsis = np.array([batch['vardsis'] for batch in batches])
        vardrnd = np.array([batch['vardrnd'] for batch in batches])
        result['normvar'] = 1 - result['vardsis'] / result['vardrnd']
        result['normvar_sem'] = _standard_error(1 - vardsis / vardrnd)
    result['nBatches'] = len(batches)
    return result


def _worst_ratio(result, metadata):
    """
    The largest standard error of a condition relative to its tolerance, over the molecules
    of the circuit. The condition has converged when this is at most 1.
    """
    with np.errstate(divide='ignore', invalid='ignore'):
        ratios = [np.ravel(result['normvar_sem'] / metadata['las_atol'])]
        if metadata.get('var_rtol') is not None:
            for key in ('vardsis', 'vardrnd'):
                tolerance = metadata['var_rtol'] * np.abs(result[key])
                ratios.append(np.ravel(result[key + '_sem'] / tolerance))
    ratios = np.concatenate(ratios)
    ratios = ratios[np.isfinite(ratios)]
    if len(ratios) == 0:
        return 0.0
    return _student(result['nBatches']) * np.max(ratios)


def _next_target(n, ratio, metadata):
    """
    The number of batches a condition with n batches should have before it is looked at
    again: n itself once it has converged, otherwise the number its spread predicts, but at
    least a tenth more than it has, at most twice as many, and never above max_batches.
    """
    if ratio <= 1:
        return n
    predicted = int(np.ceil(n * ratio**2))
    return min(max(predicted, n + max(1, n // 10)), 2 * n, metadata['max_batches'])


def run_batches(worker, tasks, metadata, desc=None, sort_key=None, per_cell=(),
                num_workers=None):
    """
    Run worker on every task in independent batches of cells, adding batches to each task
    until the standard errors of its results are within the tolerances, and return one
    result per task, in task order.

    A task is one condition of a sweep, as a tuple. worker is called with the task plus a
    seed as its last element, simulates one batch of cells (the scripts use
    metadata['nCells'] cells) from a random generator made from that seed, and returns a dict
    with at least 'vardsis' and 'vardrnd', the variances of the differences between sisters
    and between random pairs, per molecule. Each batch has its own seed, made from
    metadata['seed'], the position of the task and the number of the batch, so the batches
    are independent and the results do not depend on the number of workers.

    metadata sets the rule:
      min_batches   every task gets at least this many batches (2 or more). Use 10 or more:
                    in figure 02's burst sweep, the tasks that stopped on 5 to 9 batches
                    reported standard errors about a quarter too small
      max_batches   and at most this many, converged or not
      las_atol      tolerance on the standard error of the LAS
      var_rtol      tolerance on the standard errors of 'vardsis' and 'vardrnd', as a
                    fraction of their means; leave it out to put no condition on them
    A task has converged when every molecule of its circuit meets these (see _student for
    the allowance made for few batches).

    The result for a task holds the keys worker returned, averaged over its batches, plus
    'normvar' (the LAS, from the averaged variances), '<key>_sem' for the standard error of
    each, 'nBatches' and 'converged'. Keys named in per_cell are per-cell arrays and are
    kept for the first min_batches batches only (see _summarize).

    The batches are run in rounds: min_batches for every task, then for each task that has
    not converged as many more as its spread so far predicts (see _next_target). A round is
    one run_pool over the batches of all tasks, which desc, sort_key and num_workers are
    passed on to.
    """
    tasks = list(tasks)
    if metadata['min_batches'] < 2:
        raise ValueError('min_batches must be at least 2: a spread needs two batches')
    _compile_kernel()

    batches = [[] for _ in tasks]
    targets = [metadata['min_batches']] * len(tasks)
    results = [None] * len(tasks)
    nRounds = 0
    while True:
        # the batches each task still lacks
        jobs = [(i, b) for i in range(len(tasks)) for b in range(len(batches[i]), targets[i])]
        if not jobs:
            break
        nRounds += 1
        outputs = run_pool(worker, [tasks[i] + ([metadata['seed'], i, b],) for i, b in jobs],
                           desc=f"{desc or 'batches'}, round {nRounds}", sort_key=sort_key,
                           num_workers=num_workers)
        for (i, b), output in zip(jobs, outputs):
            if b >= metadata['min_batches']:
                output = {key: value for key, value in output.items() if key not in per_cell}
            batches[i].append(output)

        for i in sorted({i for i, _ in jobs}):
            results[i] = _summarize(batches[i], metadata, per_cell)
            ratio = _worst_ratio(results[i], metadata)
            # A task stops the first time it passes. Now and then one passes by luck, on a
            # spread that came out too small: with min_batches = 10 and las_atol = 0.01, about
            # 1.7% of tasks whose LAS is near 0 stop with under half the batches they need, and
            # their true error is then up to twice the tolerance. A second pass would guard
            # against it: on passing, give the task half as many batches again and stop only if
            # it passes once more. That cuts the 1.7% to 0.2%, but every task then runs 50% more
            # batches, so it is not done.
            results[i]['converged'] = bool(ratio <= 1)
            targets[i] = _next_target(len(batches[i]), ratio, metadata)
        nConverged = sum(result['converged'] for result in results)
        print(f"{desc or 'batches'}: round {nRounds}, {nConverged} of {len(tasks)} converged")

    nBatches = sum(result['nBatches'] for result in results)
    print(f"{desc or 'batches'}: {nBatches} batches in {nRounds} rounds")
    for i, result in enumerate(results):
        if not result['converged']:
            print(f"WARNING: task {i} has not converged after {result['nBatches']} batches")
    return results
