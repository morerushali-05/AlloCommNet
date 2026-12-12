# AlloCommNet (In Progress)

**An Integrated Multi-Layer Network Framework for Deciphering Allosteric Communication Pathways from Molecular Dynamics Simulations**
## Overview
Allostery is a fundamental regulatory mechanism in which effector binding at one site modulates protein activity at a distant orthosteric site. While Molecular Dynamics (MD) simulations capture rich conformational dynamics, translating raw trajectories into mechanistic explanations of signal propagation remains a major challenge.

**AlloCommNet** is an open-source Python framework designed to bridge structural contacts, protein dynamics, evolutionary couplings, graph theory, and machine learning into a unified computational pipeline. By integrating complementary physical and evolutionary layers, AlloCommNet maps confidence-ranked allosteric communication pathways, identifies critical bottleneck residues, and predicts functional responses at the orthosteric pocket.

---

## Core Architecture & Methodology

AlloCommNet processes protein structures (`.pdb`) and MD trajectories (`.xtc`, `.dcd`, `.trr`) across five analytical layers:

1. **Dynamic Residue Interaction Networks (RIN):** Constructs time-resolved contact graphs (`MDAnalysis`, `NetworkX`) weighted by contact persistence across MD frames, identifying signaling hubs and shortest/ensemble communication routes (Current Flow Betweenness).
2. **Elastic Network Models (GNM & ANM):** Evaluates intrinsic cooperative fluctuations via Gaussian Network Models and directional conformational transitions via Anisotropic Network Models (`ProDy`).
3. **Dynamic Cross-Correlation Analysis (DCCM):** Quantifies correlated and anti-correlated residue motions across simulated timescales.
4. **Evolutionary Coupling (SCA):** Identifies conserved, co-evolving protein sectors from Multiple Sequence Alignments via Statistical Coupling Analysis.
5. **Integrated Communication Score (ICS):** Normalizes ($0\text{–}1$ scale) and unifies structural, dynamical, and evolutionary matrices into a single consensus edge weight:
   $$\text{ICS} = w_1\text{RIN} + w_2\text{GNM} + w_3\text{ANM}_{\text{scalar}} + w_4\text{DCCM} + w_5\text{SCA}$$
6. **Orthosteric Response & Graph Neural Networks (GNN):** Tracks pocket volume and Solvent Accessible Surface Area (SASA) changes alongside `PyTorch Geometric` models trained on curated allosteric benchmarks.

---

## Development Roadmap

- [ ] **Milestone 1:** Trajectory subsampling, solvent stripping, and baseline RMSD/RMSF utilities (`io_utils.py`)
- [ ] **Milestone 2:** Physics-based dynamics and correlation engine — GNM, ANM, and DCCM (`physics_models.py`)
- [ ] **Milestone 3:** Dynamic Residue Interaction Networks and pathway routing (`network_analysis.py`)
- [ ] **Milestone 4:** Statistical Coupling Analysis (SCA) and orthosteric pocket tracking (`evolution_pocket.py`)
- [ ] **Milestone 5:** Normalized Integrated Communication Score (ICS) engine (`scoring.py`)
- [ ] **Milestone 6:** Graph Neural Network (GNN) training and interactive 3D visualizations (`py3Dmol` / `Plotly`)

---

## Quick Start (Google Colab)

AlloCommNet is optimized to run seamlessly in cloud environments (Google Colab / Kaggle) without requiring local high-end GPU hardware:

```bash
# Clone the repository
git clone https://github.com
cd AlloCommNet

# Install dependencies
pip install -r requirements.txt
```
## Author
**Rushali More**  
M.Sc. Biotechnology, Gujarat Biotechnology University  
*Research Interests: Structural Biology, Protein Dynamics, Computational Allostery, and Enzyme Engineering*
