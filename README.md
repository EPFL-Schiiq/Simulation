# A Pulse-Level Hamiltonian Simulator for NMR Quantum Computing

This repository contains the code and report for my semester project supervised by Professor Clement Javerzac and Professor Nicolas Macris.

I implement a general NMR QC simulator, with the aim of exploring the
fundamental limits of NMR computing, the quality of any NMR hardware device, and, once incorporated into a back end, controlling the SCHIIQ NMR quantum computer currently under development.
  
## Project Overview

This work aims to create a completely general simulator, whilst faithfully preserving the fundamentals (and limitations!) of NMR QC. NMR QC has seen scarce amounts of research in the last two decades, thus necessitating a from-scratch implementation. To do so, I define what is included in the simulator:

The simulator handles always-on couplings, global control fields, spectral crowding, re-focussing sequences, and ensemble measurement requirements. It does not attempt to simulate T1/T2 decoherence, finite temperature noise, pulse distortions, and other hardware imperfections such as coil sensitivity and field inhomogeneity.

## Repository Structure

- `simulator.ipynb` # complete simulator, from the Hamiltonian to the solved quantum state.
- `helpers.py` # helpers mainly for circuit optimisation
- `Fig5bVideo.mp4` # A bloch sphere animation, a screenshot of which is used in Fig 5b.
- `NMR_simulator_report.pdf` # Project report 

### simulator.ipynb

- Hamiltonian is built, arbitrary coupling graph defined alongside all qubit's gyromagnetic ratios. 
- User defined circuit (single-qubit rotations + CNOT universal gate set)  is optimised, and converted to a pulse schedule, incorporating both global control fields, and refocussing sequences, found by a coupling graph colouring and the associated Hadamard matrix.
- Uneven time evaluation grid made to speed up two-qubit gates.
- Qiskit dynamic's solver outputs solution in the rotating frame. Algorithmic
results are extracted by reading ensemble-averaged Pauli-Z population.
- Bloch sphere of reduced states is animated for the entire algorithm.
- Theory is presented to validate single qubit detuning results.


## Results

The simulator is implemented under the above constraints and shows that, under the current control model, single-qubit detuning causes the desired quantum state to be lost even for a single CNOT. While simple corrections are proposed in the report, the control model may ulimately need to be combined with optimal control methods to overcome this. A comprehensive analysis of the nature of these losses is presented, together with an evaluation of CNOT fidelity across different coupling regimes.

### Usage

The following must be defined:
- The coupling graph and qubit's gryomagnetic ratios
- dt (preset reasonable value 3 ns)
- The quantum circuit
- The speed up factor of 2 qubit gates (preset reasonable value alpha=10)
- The initial_states of the qubits

### Dependencies

Install python packages in requirements.txt. Note the downgrade in qiskit version due to the depreciation of qiskit pulse.

Guide for conda quick install of dependencies : 
1. Git clone the project on your computer
2. Open conda command prompt and go to that file (with cd Desktop...)
3. Run : "conda env create -f environment.yml" , this will create a new environment called schiiq_simulation
4. Run : "conda activate schiiq_simulation" to switch environment
5. Run : "poetry install" 
6. All dependencies are now installed (Except the ipykernel package for openning notebooks in visual code, that you'll have to accept)

## Author
- Andrew Sutcliffe

With thanks to supervisors Pierre Chevalier Kwon (FHNW), Artemiy Burov (EPFL/FHNW)

## References
See the project report for full references.
