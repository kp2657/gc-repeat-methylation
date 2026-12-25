# Environment

Figs 1-3 were built and their md5 anchors verified on the Verily Workbench Jupyter Compute Engine app (16 cores, 102 GB RAM, Linux), Python 3.12.16.

## Python packages (pinned in requirements.txt)

- numpy 2.5.4
- pandas 2.3.3
- scipy 1.18.1
- matplotlib 3.11.2
- seaborn 0.13.2
- scikit-learn 1.9.1
- statsmodels 0.15.0
- pillow 13.0.0
- pysam 0.24.1
- pyarrow 25.0.0

Third-party imports in the Figs 1-3 chain: PIL, matplotlib, numpy, pandas, scipy, seaborn, sklearn, statsmodels. pysam and pyarrow are used by the read-level and array steps.

## Command-line tools (Workbench-provided)

- plink2: PLINK v2.0.0-a.6.9LM 64-bit Intel (29 Jan 2025)
- samtools / bcftools / tabix: /opt/workbench-tools/samtools/bin (samtools 1.25)

## Fonts

Figures use Nimbus Sans (stages/fonts/*.otf, loaded by fontguard.py). Without it matplotlib falls back to another font and the PNG md5s will differ.

## Validation status

- Clean-clone reruns of the Fig 2 and Fig 3 composers and the supplementary figure reproduced the locked md5s on this setup (see README.md for the anchors).
- The md5 anchors are byte-exact only on this software stack. A different matplotlib, Pillow or font build can change PNG bytes without changing the data; compare the data tables first.
- Fixed seeds: PYTHONHASHSEED=0 and MPLBACKEND=Agg in the run scripts; OMP_NUM_THREADS=1 for the composers.

## Inputs that are not in the repo

See README.md, Data availability: the TRGT genotype arrays (universe_ml2_inputs), packed CpG data and haplotagged BAMs stay on the Workbench (All of Us controlled tier).
