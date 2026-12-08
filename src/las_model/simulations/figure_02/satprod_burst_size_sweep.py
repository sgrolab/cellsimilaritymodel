# Burst Size Sweep, repeated for each total A production rate
from datetime import datetime
import numpy as np
from las_model.utils.cell import Cell
from las_model.utils.config import PROJECT_DIR
from las_model.utils.output import save_experiment
from las_model.utils.batches import run_batches
from las_model.utils.analyze import calculate_division_differences

# Experiment metadata
metadata = {
    'experiment_name': 'burstSize_prodA',
    'experiment_directory': 'burstSize',
    'created': datetime.now().isoformat(),
    'seed': 1000,
    'nCells': 1000,     # per batch; batches are added until the errors are within tolerance
    'min_batches': 10,
    'max_batches': 1000,
    'las_atol': 0.01,     # tolerance on the standard error of the LAS
    'nCycles_equilibrium': 10,
    'Tcc': 1000,
    'circuit': 'prodsat_burst',
    'burstSizes': list(np.linspace(1,20,20)),
    'prodA_std_exponents': [0, -1, -2],   # prodA_std = 10**exponent
    'kcatA': 10**-2
}

def _simulate_single_burst(task_args):
    """Worker task simulating one batch of cells for one (prodA_std, burstSize) condition."""
    prodA, burstSize, meta, seed = task_args
    task_rng = np.random.default_rng(seed)

    print(f"Simulating burst size {burstSize} with prodA {prodA}")

    motherCell = Cell(meta['Tcc'],0,task_rng)
    motherCell.parameterize(meta['circuit'],[prodA,meta['kcatA'],burstSize])
    motherCell.equilibrate(meta['nCycles_equilibrium'])
    motherCell.run(meta['nCells'])

    molecules = motherCell.getMolecules()
    divStates = motherCell.getMotherStates()
    _, _, vardsis, vardrnd, normvar = calculate_division_differences(divStates, task_rng)

    return {
        'Aeq': np.mean(molecules[0]),
        'Beq': np.mean(molecules[1]),
        'vardsis': vardsis,
        'vardrnd': vardrnd,
        'normvar': normvar,
    }

if __name__ == '__main__':
    burstSizes = np.array(metadata['burstSizes'])
    nBursts = len(burstSizes)

    # run_batches adds a statistically independent, deterministic seed for each batch.
    # Exponent outer, burst size inner, so the flat task order maps onto the loop below
    tasks = [
        (10**exponent / burstSize, burstSize, metadata)
        for exponent in metadata['prodA_std_exponents']
        for burstSize in burstSizes
    ]

    # Batches of cells are added to each condition until its errors are within tolerance
    sweep_results = run_batches(_simulate_single_burst, tasks, metadata,
                                desc=metadata['experiment_name'],
                                sort_key=lambda task: task[0])   # start the costly points first

    # Regroup the flat results per production rate and save each as its own experiment
    for e, exponent in enumerate(metadata['prodA_std_exponents']):
        prodA_std = 10**exponent
        prodAs = prodA_std / burstSizes

        # Everything run_batches returns, with one row per burst size
        rows = sweep_results[e * nBursts:(e + 1) * nBursts]
        results = {
            k: np.stack([res[k] for res in rows], axis=0)
            for k in rows[0].keys()
        }
        Aeqs, Beqs = results['Aeq'], results['Beq']
        normvarAs, normvarBs = results['normvar'][:, 0], results['normvar'][:, 1]

        run_metadata = {
            **metadata,
            'experiment_name': f"{metadata['experiment_name']}-{-exponent}",
            'prodA_std': prodA_std,
        }

        exp_dir = save_experiment(
            experiment_name=run_metadata['experiment_name'],
            data=[burstSizes, prodAs, Aeqs, Beqs, normvarAs, normvarBs, results],
            metadata=run_metadata,
            base_dir=PROJECT_DIR / metadata['experiment_directory']
        )
        print(f"Saved experiment to {exp_dir}")
