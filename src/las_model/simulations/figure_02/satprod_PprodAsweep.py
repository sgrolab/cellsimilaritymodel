# Saturated Production sweep PprodA
from datetime import datetime
import numpy as np
from las_model.utils.cell import Cell
from las_model.utils.config import PROJECT_DIR
from las_model.utils.output import save_experiment
from las_model.utils.batches import run_batches
from las_model.utils.analyze import calculate_division_differences

# Experiment metadata
metadata = {
    'experiment_name': 'satprod_PprodAsweep',
    'experiment_directory': 'satprod',
    'created': datetime.now().isoformat(),
    'seed': 1000,
    # A batch of 1000 cells reads the random-pair variance of B about 0.4% low: a cell's random
    # partner comes from the same short lineage, whose mothers are more alike than mothers in
    # general. Every batch has this bias, so more batches do not remove it. Batches of 5000
    # cells should bring it under 0.1% (extrapolated, not measured) at no extra cost, since
    # var_rtol already asks for about 100000 cells per parameter; figures S02 and S03 would
    # then get min_batches * 5000 cells. The LAS is not affected.
    'nCells': 1000,     # per batch; batches are added until the errors are within tolerance
    'min_batches': 10,     # figures S02 and S03 use the cells of these batches
    'max_batches': 1000,
    'las_atol': 0.01,     # tolerance on the standard error of the LAS
    'var_rtol': 0.01,     # and on that of each variance, as a fraction of the variance
    'nCells_equilibrium': 10,
    'Tcc': 1000,
    'varTcc': 0,
    'circuit': 'prodsat',
    'PprodAs': list(np.logspace(-3, 2, 6)),
    'kcatA': 10**-1,
}

def _simulate_single_pprod(task_args):
    """Worker task simulating one batch of cells for one parameter value."""
    PprodAindex, PprodA, meta, seed = task_args
    task_rng = np.random.default_rng(seed)

    print(f"Simulating for PprodAindex={PprodAindex}, PprodA={PprodA}")

    motherCell = Cell(meta['Tcc'], meta['varTcc'], task_rng)
    motherCell.parameterize(meta['circuit'], [PprodA, meta['kcatA']])
    motherCell.equilibrate(meta['nCells_equilibrium'])
    motherCell.run(meta['nCells'])

    divStates = motherCell.getMotherStates()
    dsis, drnd, vardsis, vardrnd, normvar = calculate_division_differences(divStates, task_rng)

    return {
        'mother_As': divStates[0],
        'mother_Bs': divStates[1],
        'dsis': dsis,
        'drnd': drnd,
        'vardsis': vardsis,
        'vardrnd': vardrnd,
        'normvar': normvar,
    }

if __name__ == '__main__':
    # run_batches adds a statistically independent, deterministic seed for each batch
    tasks = [
        (idx, pprodA, metadata)
        for idx, pprodA in enumerate(metadata['PprodAs'])
    ]

    # Batches of cells are added to each parameter until its errors are within tolerance
    sweep_results = run_batches(_simulate_single_pprod, tasks, metadata,
                                desc=metadata['experiment_name'],
                                sort_key=lambda task: task[1],   # start the costly points first
                                per_cell=('mother_As', 'mother_Bs', 'dsis', 'drnd'))

    # Stack results along axis 0 (maintains exact same shape as sequential version)
    results = {
        k: np.stack([res[k] for res in sweep_results], axis=0)
        for k in sweep_results[0].keys()
    }

    exp_dir = save_experiment(
        experiment_name=metadata['experiment_name'],
        data=[metadata['PprodAs'], results],
        metadata=metadata,
        base_dir=PROJECT_DIR / metadata['experiment_directory'],
    )
    print(f"Experiment saved to {exp_dir}")

