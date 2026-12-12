# Interactive Colab Notebooks

This directory stores step-by-step Jupyter and Google Colab notebooks demonstrating the **AlloCommNet** workflow across sequential development milestones. 

Rather than burying raw analytical code inside notebook cells, these notebooks import functions directly from the `allocommnet/` package to execute analyses, generate plots (`Plotly`, `Matplotlib`), and render interactive 3D protein communication networks (`py3Dmol`).

## Planned Notebook Progression

1. **`01_Milestone1_DataPrep.ipynb`**: Environment setup, Google Drive mounting, trajectory subsampling, solvent stripping, and RMSD/RMSF quality checks.
2. **`02_Milestone2_PhysicsDynamics.ipynb`**: Computation and visualization of GNM fluctuations, ANM directional modes, and DCCM heatmaps.
3. **`03_Milestone3_NetworkRouting.ipynb`**: Construction of dynamic Residue Interaction Networks (RINs) and mapping allosteric-to-orthosteric communication pathways.
4. **`04_Milestone4_EvolutionAndPockets.ipynb`**: Statistical Coupling Analysis (SCA) sector mapping and orthosteric pocket volume/SASA tracking.
5. **`05_Milestone5_IntegratedScoring.ipynb`**: Computing the unified Integrated Communication Score (ICS) and benchmarking consensus pathways.
6. **`06_Milestone6_GNN_Prediction.ipynb`**: Training Graph Neural Networks (`PyTorch Geometric`) on curated allosteric benchmarks and visualizing predicted signaling hubs.
