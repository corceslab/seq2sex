# Package index

## Predict sex

Extract signal, choose thresholds and classify, in one call.

- [`predictSex()`](https://corceslab.github.io/seq2sex/reference/predictSex.md)
  : Predict sex from sequencing data

## Markers

Shipped male- and female-associated markers.

- [`getSexMarkers()`](https://corceslab.github.io/seq2sex/reference/getSexMarkers.md)
  : Get the shipped sex markers for a species, assay and genome build

## Extract signal

Male- and female-associated signal per sample, by modality.

- [`extractRNA()`](https://corceslab.github.io/seq2sex/reference/extractRNA.md)
  : Extract RNA signal
- [`extractRNABam()`](https://corceslab.github.io/seq2sex/reference/extractRNABam.md)
  : Extract RNA signal from a BAM file
- [`extractATAC()`](https://corceslab.github.io/seq2sex/reference/extractATAC.md)
  : Extract ATAC signal
- [`extractATACObject()`](https://corceslab.github.io/seq2sex/reference/extractATACObject.md)
  : Extract ATAC signal from a Signac, ArchR, MarchR or BPCells object
- [`extractATACMatrix()`](https://corceslab.github.io/seq2sex/reference/extractATACMatrix.md)
  : Extract ATAC signal from a peak or tile count matrix
- [`extractWGS()`](https://corceslab.github.io/seq2sex/reference/extractWGS.md)
  : Extract WGS signal
- [`checkDependencies()`](https://corceslab.github.io/seq2sex/reference/checkDependencies.md)
  : Check that the external command-line tools are on PATH

## Classify

Classify signal with fixed thresholds.

- [`classifySex()`](https://corceslab.github.io/seq2sex/reference/classifySex.md)
  : Classify sex from male- and female-associated signal

## Plots

- [`plotSexRatio()`](https://corceslab.github.io/seq2sex/reference/plotSexRatio.md)
  : Plot the male/female signal ratio of each sample
- [`plotSexSignal()`](https://corceslab.github.io/seq2sex/reference/plotSexSignal.md)
  : Plot male- against female-associated signal
- [`plotMarkerGenes()`](https://corceslab.github.io/seq2sex/reference/plotMarkerGenes.md)
  : Plot the CPM of each marker gene per sample (RNA)
- [`getMarkerCPM()`](https://corceslab.github.io/seq2sex/reference/getMarkerCPM.md)
  : Get the CPM of each marker gene per sample (RNA)
- [`seq2sexTheme()`](https://corceslab.github.io/seq2sex/reference/seq2sexTheme.md)
  : seq2sex ggplot theme
- [`seq2sexPalette()`](https://corceslab.github.io/seq2sex/reference/seq2sexPalette.md)
  : Color palette for seq2sex sex categories

## Data

- [`sample_data`](https://corceslab.github.io/seq2sex/reference/sample_data.md)
  : Example RNA data
