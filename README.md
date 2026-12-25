# GPCRchitect
An interactive R Shiny app that enables exploration of GPCR signalling in specific cellular contexts.<br>
GPCRchitect is [available online](https://cpsb.shinyapps.io/gpcrchitect) but can alternatively be run locally from RStudio.<br>
The underlying data and methods are described in the accompanying publication: 

Rao, Marti-Solano, et al. (2026) GPCR signalling network reconstruction uncovers cell-specific wiring and pathway-to-phenotype relationships.

## Features
- **Query GPCR signalling:** explore signalling pathways for your receptor, ligand, or interaction partner(s) of interest
- **Context selection:** select from 229 human cell types and 1,206 cell lines available
- **Optional data upload:** visualise GPCR signalling in custom cellular contexts
- **Cell model suggestion:** find cell lines with matching signalling machinery for your selected context

For step-by-step instructions, see the **Usage** tab in the app.

## Running in RStudio

### Requirements
- R (tested with 4.5.2 and 4.5.3)
- RStudio

### Installation
GPCRchitect uses `renv` to manage R package dependencies.<br>
To install the required packages and restore the environment, run:
```r
install.packages("renv")
renv::restore()
```
### Lauching the app
Once its dependencies are installed, GPCRchitect is ready to launch using:
```r
shiny::runApp()
```
