These are the original cluster-submission scripts, kept here unmodified as
an optional CLI path -- e.g. if you want to fan out SGE/SLURM jobs across a
huge manifest without going through R at all.

They are **not** called by any R function in this package. The package's
own `extract_signal_atac()` reimplements the same per-file bedtools/tabix
logic directly (see `R/extract_atac.R`), so the R and CLI paths currently
duplicate each other rather than one wrapping the other. If that
duplication becomes annoying, the cleaner fix is usually the other
direction: have `SGE-SLURM_ATAC_determineSexFromFrag.sh` submit
`Rscript -e 'seq2sex::extract_signal_atac(...)'` per sample instead of
its own inline bedtools command, so there's one implementation of the
counting logic and this script becomes a thin scheduler wrapper around it.
Left as a follow-up rather than done here, since it changes how your
existing cluster workflow is invoked.
