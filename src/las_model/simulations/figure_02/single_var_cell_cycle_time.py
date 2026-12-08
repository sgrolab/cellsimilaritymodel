# Single Molecule, vary Tcc screen 
import numpy as np 
from las_model.utils.analyze import calculate_division_differences
from datetime import datetime
from las_model.utils.cell import Cell
from las_model.utils.config import PROJECT_DIR
from las_model.utils.output import save_experiment
from las_model.utils.batches import run_batches

# Experiment metadata
metadata = {
    'experiment_name': 'single_var_cell_cycle_time',
    'experiment_directory': 'varTcc',
    'created': datetime.now().isoformat(),
    'seed': 1000,
    'nCells': 1000,     # per batch; batches are added until the errors are within tolerance
    'min_batches': 10,
    'max_batches': 1000,
    'las_atol': 0.01,     # tolerance on the standard error of the LAS
    'nCells_equilibrium': 10,
    'Tcc': 1000,
    'varTccs': list(np.logspace(0,3,11)),
    'circuit': 'single',
    'PprodA': 10**-1,
}

# === Simulate one batch of mother cells for one varTcc value ==================================
def _simulate_single_varTcc(task_args):
    varTcc, seed = task_args

    # Pin random seed
    rng = np.random.default_rng(seed=seed)

    print(f"Simulating for varTcc: {varTcc}")

    motherCell = Cell(metadata['Tcc'],varTcc,rng)
    motherCell.parameterize(metadata['circuit'],[metadata['PprodA']])
    motherCell.equilibrate(metadata['nCells_equilibrium'])

    # Run mother cell 
    motherCell.run(metadata['nCells'])

    # Get mother states and calculate division differences
    divStates = motherCell.getMotherStates()
    _, _, vardsis, vardrnd, normvar = calculate_division_differences(divStates, rng)

    return {
        'vardsis': vardsis,
        'vardrnd': vardrnd,
        'normvar': normvar,
    }

# === Iterate over varTcc values, adding batches to each until its errors are within tolerance =
tasks = [(varTcc,) for varTcc in metadata['varTccs']]
sweep_results = run_batches(_simulate_single_varTcc, tasks, metadata,
                            desc=metadata['experiment_name'])

# Stack results 
results = {
    key: np.stack([res[key] for res in sweep_results], axis=0)
    for key in sweep_results[0].keys()
}

# Save results 
exp_dir = save_experiment(
    experiment_name=metadata['experiment_name'],
    data = [metadata['varTccs'], results],
    metadata = metadata,
    base_dir=PROJECT_DIR / metadata['experiment_directory'],
)
print(f"Experiment saved to: {exp_dir}")
