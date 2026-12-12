## Prerequisites

Ensure the following tools are installed:

- Python 3
- C++ compiler
- pip


## Workflow
workflow.py 
    -> run_datasets > simulate_dataset 
    -> run_workflow  > extract_signatures, logistic_regression, plot_results

    extract_signatures -> process_simulation -> calculate_signature (path_sig.py)
    (looping over window sizes) -> (making chunks) -> 


## Installation and Setup

### 1. Create a Virtual Environment

Create a virtual environment:

```
python -m venv venv
```

Activate the virtual environment:

**Linux/macOS**

```
source venv/bin/activate
```

**Windows**

```
venv\Scripts\activate
```

### 2. Install Required Packages

Install the dependencies listed in `requirements.txt`:

```
pip install -r requirements.txt
```

### 3. Number of Simulations

Set the desired number of simulation `n_samples` in `workflow.py`.

### 4. Compile the C++ Simulator

Navigate to the simulator directory:

```
cd ./SEIR-Simulator-0.2.5/
```

Compile the SEIR simulator:

```
make seir_simulator_gamma
```

### 5. Run the Workflow

From the project root directory, run:

```
chmod +x run_py_scripts.sh
```
then,
```
./run_py_scripts.sh
```

This command runs the Python scripts and initiates the simulation workflow.


