# 🧬 BLASTpno

[![Version](https://img.shields.io/badge/version-0.1.0-blue.svg)](#)
[![Python](https://img.shields.io/badge/python-%3E%3D3.10-brightgreen)](#)
[![License](https://img.shields.io/badge/license-GPLv3-orange.svg)](#)

A modular pipeline for orthogroup-based protein divergence analysis and knowledge table construction. 

**BLASTpno is NOT just a BLAST tool.** It is an **Orthogroup Knowledge Construction System** designed to extract decision-ready data assets for downstream AI-driven enzyme discovery and structural biology.

---

## ✨ Key Features

* **Decoupled Architecture:** Clean separation of codebase and massive sequence databases.
* **Waterfall Dual-Database Annotation:** Utilizes Swiss-Prot for high-confidence functional assignments and UniRef90 for broad-spectrum homology and structural domain validation.
* **Defensive Engineering (Checkpoints):** Built-in state-saving mechanism. If the pipeline is interrupted, it resumes exactly where it left off.
* **Global Traceability:** Forces strict `Strain|Gene` prefixing across the entire pangenome to ensure zero ID collisions.
* **3D Quality Control:** Employs Identity, Coverage, and E-value metrics simultaneously to eliminate short-fragment false positives.

---

## ⚙️ Installation

We highly recommend using `conda` to manage the external bioinformatics engines, followed by `pip` for the BLASTpno CLI.

```bash
# 1. Clone the repository
git clone [https://github.com/jbjsjb/BLASTpno.git](https://github.com/jbjsjb/BLASTpno.git)
cd BLASTpno

# 2. Create the environment with core dependencies
conda create -n blastpno python=3.10 mmseqs2 mafft pyrodigal -c conda-forge -c bioconda -y
conda activate blastpno

# 3. Install BLASTpno as a global CLI tool
pip install -e .

🗄️ Database Setup
BLASTpno requires local installations of the Swiss-Prot and UniRef90 databases. By default, the pipeline expects them at:

~/Databases/mmseqs/swissprot/sprot

~/Databases/mmseqs/uniref90/uniref90DB

(You can modify these paths in blastpno/config.py if your databases are located elsewhere).

🚀 Quick Start
Run the pipeline by pointing it to your input genomes directory:

Bash
blastpno \
  --genomes ./example_genomes/ \
  --workdir ./test_run/ \
  --threads 8
🔄 Pipeline Workflow
Step 1: Gene Prediction (Standardized Strain|Gene IDs via Pyrodigal).

Step 2: Orthogroup Clustering (Pangenome-scale clustering via MMseqs2).

Step 3: Pairwise Matrix (Micro-alignment via MAFFT).

Step 4: Knowledge Table (Waterfall dual-database functional annotation).

📊 Outputs
BLASTpno abandons intermediate clutter and directly outputs two analytical tables in the 04_subfamily directory:

The Knowledge Table (global_difference_summary.tsv): A 15-column macro dashboard sorted by mutational potential, featuring Swiss-Prot functions and UniRef90 homolog metrics.

The Pairwise Network (cluster_pairwise_identity.tsv): A graph-theory edge list containing all pairwise identities and exact AA/NT differences within every cluster.

📜 License & Citations
This project is licensed under the GNU General Public License v3.0 (GPLv3).

Acknowledgements:
If you use BLASTpno in your research, please ensure you also cite the underlying engines that power this platform:

MMseqs2: Steinegger M & Söding J. (2017). Nature Biotechnology.

MAFFT: Katoh K, et al. (2002). Nucleic Acids Research.

Pyrodigal: Larralde M. (2022). Journal of Open Source Software.

UniProt Consortium (2023). Nucleic Acids Research.