# Package index

## Predict sex

Extract signal, choose thresholds and classify, in one call.

- [`predictSex()`](https://www.corceslab.com/seq2sex/reference/predictSex.md)
  : Predict sex from sequencing data

## Markers

Shipped male- and female-associated markers.

- [`getSexMarkers()`](https://www.corceslab.com/seq2sex/reference/getSexMarkers.md)
  : Get the shipped sex markers for a species, modality and genome build

## Extract signal

Male- and female-associated signal per sample, by modality.

- [`extractRNA()`](https://www.corceslab.com/seq2sex/reference/extractRNA.md)
  : Extract RNA signal
- [`extractRNABam()`](https://www.corceslab.com/seq2sex/reference/extractRNABam.md)
  : Extract RNA signal from a BAM file
- [`extractATAC()`](https://www.corceslab.com/seq2sex/reference/extractATAC.md)
  : Extract ATAC signal
- [`extractATACObject()`](https://www.corceslab.com/seq2sex/reference/extractATACObject.md)
  : Extract ATAC signal from a Signac, ArchR, MarchR or BPCells object
- [`extractATACMatrix()`](https://www.corceslab.com/seq2sex/reference/extractATACMatrix.md)
  : Extract ATAC signal from a peak or tile count matrix
- [`extractWGS()`](https://www.corceslab.com/seq2sex/reference/extractWGS.md)
  : Extract WGS signal
- [`checkDependencies()`](https://www.corceslab.com/seq2sex/reference/checkDependencies.md)
  : Check that the external command-line tools are on PATH

## Classify

Classify signal with fixed thresholds.

- [`classifySex()`](https://www.corceslab.com/seq2sex/reference/classifySex.md)
  : Classify sex from male- and female-associated signal

## Plots

The calls against the thresholds, male against female signal, and the
markers behind each call.

- [`plotSexRatio()`](https://www.corceslab.com/seq2sex/reference/plotSexRatio.md)
  : Plot the male/female signal ratio of each sample
- [`plotSexSignal()`](https://www.corceslab.com/seq2sex/reference/plotSexSignal.md)
  : Plot male- against female-associated signal
- [`plotMarkers()`](https://www.corceslab.com/seq2sex/reference/plotMarkers.md)
  : Plot the marker signal behind each call
- [`getMarkerCPM()`](https://www.corceslab.com/seq2sex/reference/getMarkerCPM.md)
  : Get the CPM of each marker gene per sample (RNA)
- [`seq2sexTheme()`](https://www.corceslab.com/seq2sex/reference/seq2sexTheme.md)
  : seq2sex ggplot theme
- [`seq2sexPalette()`](https://www.corceslab.com/seq2sex/reference/seq2sexPalette.md)
  : Color palette for seq2sex sex categories

## Data

- [`sample_data`](https://www.corceslab.com/seq2sex/reference/sample_data.md)
  : Example RNA data
