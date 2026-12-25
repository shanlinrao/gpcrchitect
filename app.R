# Copyright 2026 Shanlin Rao
# 
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
# 
#    https://www.apache.org/licenses/LICENSE-2.0
#    
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

suppressPackageStartupMessages({
  
  library(shiny)
  library(shinyjs)
  library(shinyWidgets)
  library(shinyBS)
  library(shinycssloaders)
  
  library(jsonlite)
  
  library(igraph)
  library(ggplot2)
  library(ggraph)
  library(ggrepel)
  
  library(ggpolypath)
  library(gganatogram)
  library(egg)
  
  library(plyr)
  library(data.table)
  
})

source('R/stylistic.R')
source('R/functions.R')


# RETRIEVE NETWORK DATA ########################################################

data.updated <- 'January 2026'
data.version <- 'v2026.01'

GPCRdb.accessed <- '2025-06'
Gproteindb.accessed <- 'February 2024'
GtoPdb.release <- '2025.4'
HPA.version <- 'v23.0'

# curated non-zero edges with corresponding nodes annotated with expression data
nodes.valid <- read.csv(paste0('data/network_nodes_curated_', data.version, '.csv'))
edges.valid <- read.csv(paste0('data/network_edges_curated_', data.version, '.csv'))

# all protein/protein interaction data collected
edges.raw <- read.csv(paste0('data/network_edges_raw_', data.version, '.csv'))

# merge Gα isoform interactions
nodes.valid[
  nodes.valid$node_id %in% c('GNASL', 'GNASS'), c('node_id', 'alt_name')
] <- 'GNAS'
nodes.valid[
  nodes.valid$node_id %in% c('GNAOA', 'GNAOB'), c('node_id', 'alt_name')
] <- 'GNAO'
nodes.valid <- nodes.valid[!duplicated(nodes.valid$node_id),]

edges.valid$node2.name <- revalue(
  edges.valid$node2.name, c(GNASL='GNAS', GNASS='GNAS', GNAOA='GNAO', GNAOB='GNAO')
  )
edges.valid <- edges.valid[!duplicated(edges.valid[, 1:2]),]

edges.raw$node2.name <- revalue(
  edges.raw$node2.name, c(GNASL='GNAS', GNASS='GNAS', GNAOA='GNAO', GNAOB='GNAO')
)
edges.raw <- edges.raw[!duplicated(edges.raw),]


# additional information for receptors: data scores and primary Gα coupling
nodes.info <- read.csv(paste0('data/network_GPCR_info_', data.version, '.csv'))

# mapping Gα subtype to family
map.fam <- c(
  'GNAS'='s', 'GNAL'='s',
  'GNAI1'='i/o', 'GNAI2'='i/o', 'GNAI3'='i/o', 'GNAO'='i/o', 'GNAZ'='i/o', 'GNAT3'='i/o', 
  'GNAQ'='q/11', 'GNA11'='q/11', 'GNA14'='q/11', 'GNA15'='q/11', 
  'GNA12'='12/13', 'GNA13'='12/13'
)


# all GPCR pathway proteins
pathway.proteins <- as.data.frame(fromJSON(
  paste0('data/GPCR_pathway_proteins_', GPCRdb.accessed, '.json')
))

interactors <- c('Gα', 'β-arrestin', 'RAMP', 'RGS')


# expression level data (HPA version 23.0)
# RNA expression in 229 cell types and 1206 cell lines
ntpm.cell.type <- read.csv(paste0('data/expression_cell_types_HPA_', HPA.version, '.csv'))
ntpm.cell.line <- read.csv(paste0('data/expression_cell_lines_HPA_', HPA.version, '.csv'))


# DEFAULT SELECTIONS ###########################################################

# all receptors available
rec.all <- sort(nodes.valid$node_id[
  nodes.valid$interactor == 'GPCR' & !grepl('\\|', nodes.valid$node_id)
])

# receptors with Gα coupling info
rec.coupled <- sort(nodes.valid$node_id[
  nodes.valid$node_id %in% edges.valid$node1.name[edges.valid$edge.type == 'GPCR/Gα']
])

# options for querying by receptor
rec.sel <- rec.coupled
# target addition options for ligand
rec.sel2 <- rec.all


# data for receptors with incomplete info
rec.excl <- rec.all[!rec.all %in% rec.sel]
edges.excl <- edges.valid[
  edges.valid$node1.name %in% rec.excl | edges.valid$node2.name %in% rec.excl,
]

# data for receptors with Gα coupling info
edges.coupled <- edges.valid[
  !edges.valid$node1.name %in% rec.excl & 
    !edges.valid$node2.name %in% rec.excl &
    edges.valid$edge.type != 'RGS/ligand',
]
nodes.coupled <- nodes.valid[
  nodes.valid$node_id %in% edges.coupled$node1.name |
    nodes.valid$node_id %in% edges.coupled$node2.name,
]

# ligand selection
nodes.lig <- nodes.coupled[nodes.coupled$interactor == 'ligand',]
nodes.lig <- nodes.lig[order(nodes.lig$family, nodes.lig$node_id),]
lig.sel <- nodes.lig$node_id


# pathway components
nodes.co <- nodes.valid$node_id[
  nodes.valid$interactor %in% c('Gα', 'β-arrestin', 'RAMP')
]

co.nested <- split(
  nodes.valid$node_id[nodes.valid$interactor %in% c('Gα', 'β-arrestin', 'RAMP')],
  factor(
    nodes.valid$class[nodes.valid$interactor %in% c('Gα', 'β-arrestin', 'RAMP')],
    levels = unique(nodes.valid$class[nodes.valid$interactor %in% c('Gα', 'β-arrestin', 'RAMP')])
  )
)


# cell lines available
cell.lines.1206 <- strsplit(nodes.valid$cell_line[nodes.valid$node_id == 'ARRB2'], ', ')[[1]]


# create df template for anatogram (22 organs)
tissues.31 <- unique(unlist(strsplit(nodes.valid$tissue31[nodes.valid$interactor == 'GPCR'], ', ')))
tissues.31 <- revalue(gsub(' ', '_', tissues.31), c(pbmc='leukocyte', heart_muscle='heart'))

organs.22 <- c(intersect(tissues.31, intersect(hgMale_key$organ, hgFemale_key$organ)), 'tongue')
tissues.22 <- gsub('_', ' ', revalue(organs.22, c(leukocyte='pbmc', heart='heart_muscle')))
df.anatogram <- data.frame(organs.22, tissues.22)


# DEFAULT SETTINGS #############################################################

node.size.max <- 5

data.options <- c(
  'curated interactions',
  'all reported interactions'
)

info.title <- '<i>Notes on protein interaction data</i>'

info.text <- paste0(
  'By default displaying curated set ',
  'of interactions that show greater ',
  'agreement between the collected datasets. ',
  'Alternatively, all protein interactions reported ', 
  'by at least one dataset may be displayed. ',
  '<br><br>Please also find an option below to ',
  '<b>add interaction data</b> that are not ',
  'included in the network plot, and use the ',
  '&#39;Show potential&#39; and &#39;Show components&#39; buttons ',
  'to update the plots.'
)


# USER INTERFACE OBJECT ########################################################

UI <- fluidPage(
  
  # to hide optional panels
  useShinyjs(),
  
  tags$head(
    # information icon popover
    tags$style(HTML(sprintf(
      'body {font-family: %1$s;} 
      .popover-content {font-family: %1$s; text-align: justify; color: #44546a;}
      .popover-title {font-family: %1$s; text-align: center;}', typeface
    ))),
    
    # reduce main page tab margin
    tags$style(HTML('#architect .nav-tabs > li > a {padding: 10px 6px;')),
    
    # inline format for nTPM input
    tags$style(HTML(
      '#inline label {display: table-cell;} 
      #inline .form-group {display: table-row;}'
    )),
    
    # reduce file upload panel space
    tags$style(HTML('#uploaded {margin-top: 0px !important;}'))
  ),
  
  ## Welcome page ==============================================================
  div(
    id = 'welcome.page',
    
    titlePanel(HTML(
      'Hello and welcome to 
      <span style="color: #003e74">GPC</span><span style="color: #7f7f7f">Rchitect</span>!'
    )),
    p(HTML(
      'An R Shiny app for reconstructing <u>G</u>PCR <u>P</u>athways in <u>C</u>ells.'
    )),
    
    tabsetPanel(
      tabPanel(
        'Query',
        div(style = 'margin-top: 20px;', 
            p("Please click 'Continue' to begin your query on GPCR signalling.")),
        actionButton(
          inputId = 'continue', 
          label = HTML('Continue to GPCRchitect&nbsp;<i class="fa fa-angle-right"></i>')
        ),
        div(
          style = 'margin-top: 15px;',
          tags$img(
            src = paste0('network_plot_', data.version, '.png'),
            width = '850px'
          )
        )
      ),
      
      ### usage tab ============================================================
      tabPanel(
        'Usage',
        h3('Using GPCRchitect'),
        HTML("
        <p>
          GPCRchitect enables interactive exploration of GPCR signalling in specific 
          cellular contexts.
        </p>
        
        <p>
          To read more about the underlying data, please see the accompanying <a href='#'>publication</a>.<br>
          GPCRchitect can also be run locally from RStudio. The full source code 
          and network data are available at our 
          <a href='https://github.com/shanlinrao/gpcrchitect' target='_blank'>GitHub repository</a>.
        </p>
        
        <h4 style='margin-top: 20px;'>Querying GPCR signalling</h4>
        
        <p style='margin-bottom: 0;'><strong>
          Step I. Select receptor, ligand, or interaction partner(s) of interest
        </strong></p>
        <ul style='list-style-type: square; padding-left: 20px;'>
          <li>
            Click <strong>'Show signalling potential'</strong> to 
            view the full signalling profile based on available interaction data 
            (see the References tab for dataset sources)
          </li>
          <li>
            For querying by ligand, <strong>'Add target'</strong> allows 
            inclusion of one or more additional target GPCRs known to the user, 
            visualised by updating the plot
          </li>
          <li>
            For all query types, additional interactions known to the user may 
            be specified in the <strong>'Add GPCR interaction'</strong> section and 
            visualised by updating the plot
          </li>
        </ul>
        
        <p style='margin-bottom: 0;'><strong>
          Step II. Select cell type, cell line, or user-defined context of interest
        </strong></p>
        <ul style='list-style-type: square; padding-left: 20px;'>
          <li>
            Cell type: selection from tissues and cell types expressing at least 
            one relevant GPCR, or at least one interaction partner when querying 
            by partner, based on available transcriptomics data
          </li>
          <li>
            Cell line: selection from 1,206 cell lines, expressing at least one 
            queried protein or otherwise, based on available transcriptomics data
          </li>
          <li>
            Custom: selection from cells or conditions provided in user-uploaded 
            expression data; see also the 
            <strong>'Upload custom expression data'</strong> option below
          </li>
          <li>
            Click <strong>'Show components expressed'</strong> to examine signalling 
            within the chosen cellular context
          </li>
        </ul>
        
        <p style='margin-bottom: 0;'><strong>
          Optional: Upload custom expression data
        </strong></p>
        <ul style='list-style-type: square; padding-left: 20px;'>
          <li>
            To explore GPCR signalling in custom expression contexts, please 
            provide a CSV file with one row per expressed component per context, 
            containing:<br>
            (i) a context column named 'Cell' or 'Condition', and<br>
            (ii) a 'Gene' or 'Protein' identifier column specifying the GPCRs or 
            interaction partners expressed in the corresponding context; 
            GPCRchitect accepts HGNC gene symbols or UniProt IDs, respectively
          </li>
          <li>
            Optionally, a 'TPM' or 'Value' column may be provided to enable 
            quantitative filtering by expression level
          </li>
          <li>
            Upon successful upload, the data will be incorporated and can be 
            visualised using the <strong>'Custom'</strong> tab, as described above
          </li>
        </ul>
        
        <p style='margin-bottom: 0;'><strong>
        Optional: View cell model suggestion for the chosen cellular context
        </strong></p>
        <ul style='list-style-type: square; padding-left: 20px;'>
          <li>
            GPCRchitect offers suggestions of cell lines expressing GPCR
            interaction partners matching the selected context; 
            click <strong>'Find cell lines'</strong> to view them
          </li>
        </ul>
        ")
      ),
      
      ### references tab =======================================================
      tabPanel(
        'References',
        h3('References'),
        HTML(paste0('
        <h4 style="margin-top: 20px;">Primary citation</h4>
        <p>
          If you use GPCRchitect in your work, please cite:
        </p>
        <p>
          Rao, Marti-Solano, et al. (2026) GPCR signalling network reconstruction uncovers cell-specific wiring and pathway-to-phenotype relationships.
        </p>
        
        <h4 style="margin-top: 20px;">Underlying data sources</h4>
        <p>
          <i>Updated: ', data.updated, ' (network data ', data.version, ')</i>
        </p>
        <ul style="list-style-type: none; padding-left: 0;">
        
          <li><strong>GPCR/Gα</strong>
          <ul style="list-style-type: circle;">
            <li>Avet et al. (2022) <i>eLife</i> 11, e74101, DOI: 10.7554/eLife.74101</li>
            <li>Harding et al. (2022) <i>Nucleic Acids Res</i> 50, D1282–D1294, DOI: 10.1093/nar/gkab1010</li>
            <li>Inoue et al. (2019) <i>Cell</i> 177, 1933–1947, DOI: 10.1016/j.cell.2019.04.044</li>
            <li>Lu et al. (2021) <i>PLoS One</i> 16, e0247743, DOI: 10.1371/journal.pone.0247743</li>
            <li>Masuho et al. (2023) <i>Cell Rep</i> 42, 113173, DOI: 10.1016/j.celrep.2023.113173</li>
            <li>Okashah et al. (2019) <i>Proc Natl Acad Sci U S A</i> 116, 12054–12059, DOI: 10.1073/pnas.1905993116</li>
            <li>Okashah et al. (2020) <i>Proc Natl Acad Sci U S A</i> 117, 21723–21730, DOI: 10.1073/pnas.2003787117</li>
            <li>Olsen et al. (2020) <i>Nat Chem Biol</i> 16, 841–849, DOI: 10.1038/s41589-020-0535-8</li>
          </ul>
          Retrieved via GPCRdb (<a href="https://gproteindb.org/signprot/coupling_datasets" target="_blank">https://gproteindb.org/signprot/coupling_datasets</a>, accessed ',
          Gproteindb.accessed,')
          alongside unpublished datasets therein; 
          Pándy-Szekeres et al. (2024) <i>Nucleic Acids Res</i> 52, 
          D466–D475, DOI: 10.1093/nar/gkad1089
          </li>
          
          <li style="margin-top: 5px;"><strong>GPCR/β-arrestin</strong>
          <ul style="list-style-type: circle;">
            <li>Avet et al. (2022) <i>eLife</i> 11, e74101, DOI: 10.7554/eLife.74101</li>
            <li>Drube et al. (2022) <i>Nat Commun</i> 13, 540, DOI: 10.1038/s41467-022-28152-8</li>
            <li>Zeghal et al. (2023) <i>Nat Commun</i> 14, 3684, DOI: 10.1038/s41467-023-39132-x</li>
          </ul>
          </li>
          
          <li style="margin-top: 5px;"><strong>GPCR/RAMP</strong>
          <ul style="list-style-type: circle;">
            <li>Kotliar et al. (2024) <i>Sci Adv</i> 10, eado9959, DOI: 10.1126/sciadv.ado9959</li>
            <li>Lorenzen et al. (2019) <i>Sci Adv</i> 5, eaaw2778, DOI: 10.1126/sciadv.aaw2778</li>
            <li>Mackie et al. (2019) <i>Proc Natl Acad Sci U S A</i> 116, 24093–24099, DOI: 10.1073/pnas.1905561116</li>
          </ul>
          </li>
          
          <li style="margin-top: 5px;"><strong>Gα/RGS</strong>
          <ul style="list-style-type: circle;">
            <li>Masuho et al. (2020) <i>Cell</i> 183, 503–521, DOI: 10.1016/j.cell.2020.08.052</li>
          </ul>
          </li>
          
          <li style="margin-top: 5px;"><strong>GPCR/ligand</strong>
          <ul style="list-style-type: circle;">
            <li>
              The IUPHAR/BPS Guide to Pharmacology (release ', GtoPdb.release, '; <a href="https://www.guidetopharmacology.org" target="_blank">https://www.guidetopharmacology.org</a>), 
              Harding et al. (2026) <i>Nucleic Acids Res</i> 54, D1446–D1456, DOI: 10.1093/nar/gkaf1067
            </li>
          </ul>
          </li>
          
          <li style="margin-top: 5px;"><strong>Single-cell transcriptomics</strong>
          <ul style="list-style-type: circle;">
            <li>
              The Human Protein Atlas (', HPA.version, '; <a href="https://www.proteinatlas.org" target="_blank">https://www.proteinatlas.org</a>); 
              Karlsson et al. (2021) <i>Sci Adv</i> 7, eabh2169, DOI: 10.1126/sciadv.abh2169; 
              Jin et al. (2023) <i>Nat Commun</i> 14, 5417, DOI: 10.1038/s41467-023-41132-w
            </li>
          </ul>
          </li>
          
        </ul>
        '))
      ),
      
      ### contact tab ==========================================================
      tabPanel(
        'Contact',
        h3('Contact'),
        HTML('
        GPCRchitect is developed by the 
        <a href="https://www.phar.cam.ac.uk/research/marti" target="_blank">Marti-Solano Lab</a> 
        in the Department of Pharmacology, University of Cambridge.
        ')
      )
    )
  ),
  
  ## Query page ================================================================
  hidden(
    div(
      id = 'architect',
      
      div(style = 'margin-bottom: 20px;', titlePanel('Query GPCR signalling')),
      
      div(
        style = 'position: absolute; top: 20px; right: 20px; z-index: 1000;',
        actionButton(inputId = 'return', label = 'Home', icon = icon('angle-left')
        )
      ),
      
      fluidRow(
        
        ### sidebar panel: receptor or ligand input ============================
        column(
          4,
          tabsetPanel(
            id = 'begintabId',
            tabPanel(
              'By receptor', 
              value = 'tab.query.receptor', 
              p(''),
              wellPanel(
                selectInput(
                  inputId = 'rec.name',
                  label = 'Receptor:',
                  choices = rec.sel
                ),
                selectInput(
                  inputId = 'rec.data',
                  label = tags$span(
                    'Data selection:', 
                    bsButton(
                      'datainfo', label = '', 
                      icon = icon('info'), 
                      size = 'extra-small'
                    )
                  ),
                  selected = data.options[1],
                  choices = data.options
                ),
                bsPopover(
                  id = 'datainfo',
                  title = info.title,
                  content = info.text,
                  placement = 'right',
                  trigger = 'hover',
                  options = list(container = 'body')
                ),
                actionButton(
                  inputId = 'rec.show', 
                  label = 'Show signalling potential'
                ), br(), br(),
                htmlOutput(outputId = 'GtoP.ligs')
              )
            ),
            tabPanel(
              'By ligand', 
              value = 'tab.query.ligand', 
              p(''),
              wellPanel(
                selectInput(
                  inputId = 'lig.name',
                  label = 'Ligand:',
                  choices = lig.sel[1]
                ),
                selectInput(
                  inputId = 'lig.data',
                  label = tags$span(
                    'Data selection:', 
                    bsButton(
                      'datainfo2', label = '', 
                      icon = icon('info'), 
                      size = 'extra-small'
                    )
                  ),
                  selected = data.options[1],
                  choices = data.options
                ),
                bsPopover(
                  id = 'datainfo2',
                  title = info.title,
                  content = info.text,
                  placement = 'right',
                  trigger = 'hover',
                  options = list(container = 'body')
                ),
                actionButton(
                  inputId = 'lig.show', 
                  label = 'Show signalling potential'
                ), br(), br(),
                htmlOutput(outputId = 'target.list')
              ),
              wellPanel(
                selectInput(
                  inputId = 'add.tar',
                  label = 'Add target:',
                  choices = NULL
                ),
                actionButton(
                  inputId = 'update.tar', 
                  label = 'Add entry'
                ),
                actionButton(
                  inputId = 'reset.tar', 
                  label = 'Reset'
                ),
                br(), br(),
                textOutput(outputId = 'added.tar.list')
              )
            ),
            
            ### sidebar panel: pathway input ===================================
            tabPanel(
              'By partner', 
              value = 'tab.query.pathway', 
              p(''),
              wellPanel(
                div(
                  purrr::map(seq_along(co.nested), ~ {
                    tagList(
                      checkboxInput(
                        inputId = names(co.nested)[[.x]], 
                        label = HTML(gsub(
                          '\\]', '</sub>', 
                          gsub('\\[', '<sub>', names(co.nested)[[.x]])
                        )), 
                        value = TRUE
                      ),
                      div(style = 'margin-left: 20px;',
                          checkboxGroupInput(
                            inputId = paste0(names(co.nested)[[.x]], '_co'), 
                            label = NULL,
                            choices = purrr::pluck(co.nested[[.x]]),
                            selected = purrr::pluck(co.nested[[.x]])
                          )
                      )
                    )
                  })),
                selectInput(
                  inputId = 'path.data',
                  label = tags$span(
                    'Data selection:', 
                    bsButton(
                      'datainfo3', label = '', 
                      icon = icon('info'), 
                      size = 'extra-small'
                    )
                  ),
                  selected = data.options[1],
                  choices = data.options
                ),
                bsPopover(
                  id = 'datainfo3',
                  title = info.title,
                  content = info.text,
                  placement = 'right',
                  trigger = 'hover',
                  options = list(container = 'body')
                ),
                actionButton(
                  inputId = 'path.show', 
                  label = 'Show signalling potential'
                )
              )
            )
          ),
          
          ### sidebar panel: cell selection ====================================
          tabsetPanel(
            id = 'celltabId',
            tabPanel(
              'By cell type', 
              value = 'tab.cell.type', 
              p(''),
              wellPanel(
                selectInput(
                  inputId = 'tissue.name',
                  label = 'Tissue:',
                  choices = NULL),
                selectInput(
                  inputId = 'cell.type.name',
                  label = 'Cell type:',
                  choices = NULL),
                div(
                  id = 'inline', 
                  numericInput(
                    inputId = 'nTPM.endo',
                    label = paste0('Mean nTPM ≥', intToUtf8(8194)),
                    value = 0.1,
                    min = 0.1,
                    max = 99999,
                    step = 0.1
                  )
                ), p(''),
                actionButton(
                  inputId = 'cell.type.show', 
                  label = 'Show components expressed'
                ),
                htmlOutput(outputId = 'cell.type.others')
              )
            ),
            tabPanel(
              'By cell line', 
              value = 'tab.cell.line', 
              p(''),
              wellPanel(
                selectizeInput(
                  inputId = 'cell.line.name',
                  label = 'Cell line expressing at least one GPCR or partner queried:',
                  multiple = TRUE,
                  options = list(maxItems = 1),
                  choices = NULL),
                selectizeInput(
                  inputId = 'cell.line.name2',
                  label = 'Select from other cell lines:',
                  multiple = TRUE,
                  options = list(maxItems = 1),
                  choices = NULL),
                div(
                  id = 'inline', 
                  numericInput(
                    inputId = 'nTPM.model',
                    label = paste0('nTPM ≥', intToUtf8(8194)),
                    value = 0.1,
                    min = 0.1,
                    max = 99999,
                    step = 0.1
                  )
                ), p(''),
                actionButton(
                  inputId = 'cell.line.show', 
                  label = 'Show components expressed'),
                htmlOutput(outputId = 'cell.line.others')
              )
            ),
            tabPanel(
              'Custom', 
              value = 'tab.cell.custom', 
              div(style = 'margin-top: 10px;', 
                  p("Please use the 'Upload' panel below to import your expression data.")),
              wellPanel(
                selectizeInput(
                  inputId = 'user.cell.name',
                  label = 'Context where at least one queried protein is found:',
                  multiple = TRUE,
                  options = list(maxItems = 1),
                  choices = NULL),
                selectizeInput(
                  inputId = 'user.cell.name2',
                  label = 'Select from another context:',
                  multiple = TRUE,
                  options = list(maxItems = 1),
                  choices = NULL),
                div(
                  id = 'inline', 
                  numericInput(
                    inputId = 'user.level',
                    label = paste0('Level ≥', intToUtf8(8194)),
                    value = 0.1,
                    min = 0.1,
                    max = 99999,
                    step = 0.1
                  )
                ), p(''),
                actionButton(
                  inputId = 'user.cell.show', 
                  label = 'Show components expressed'
                ),
                htmlOutput(outputId = 'user.cell.others')
              )
            )
          ),
          
          ### sidebar panel: optional inputs ===================================
          materialSwitch(
            inputId = 'show.panel1', 
            label = div(
              'Add GPCR interaction', 
              style = 'font-size: 20px; color: #44546a; margin-bottom: -20px;'
            ),
            value = FALSE, inline = TRUE, width = '300px'
          ),
          
          hidden(wellPanel(
            id = 'add.data',
            selectInput(
              inputId = 'add.for',
              label = 'Receptor:',
              choices = NULL
            ),
            selectInput(
              inputId = 'add.node',
              label = 'Additional protein node(s):',
              choices = NULL
            ),
            actionButton(
              inputId = 'update.data', 
              label = 'Add entry'
            ),
            actionButton(
              inputId = 'reset.data', 
              label = 'Reset'
            ),
            br(), br(),
            textOutput(outputId = 'added.node.list')
          )),
          
          materialSwitch(
            inputId = 'show.panel2', 
            label = div(
              'Upload expression data', 
              style = 'font-size: 20px; color: #44546a; margin-bottom: -20px;'
            ),
            value = FALSE, 
            inline = TRUE, 
            width = '300px'
          ),
          
          hidden(wellPanel(
            id = 'custom.expression',
            div('Please upload a CSV file.', style = 'margin-bottom: -10px;'),
            fileInput(
              inputId = 'uploaded',
              label = '',
              multiple = FALSE,
              accept = c('.csv'),
              width = NULL,
              buttonLabel = 'Browse...',
              placeholder = 'No file selected',
              capture = NULL
            ),
            htmlOutput(outputId = 'upload.error')
          )),
          
          materialSwitch(
            inputId = 'show.panel3', 
            label = div(
              'Cell model suggestion', 
              style = 'font-size: 20px; color: #44546a; margin-bottom: -20px;'
            ),
            value = FALSE, 
            inline = TRUE, 
            width = '300px'
          ),
          
          hidden(wellPanel(
            id = 'suggest.model',
            div(
              'For reconstitution of receptor signalling in selected cell type.',
              style = 'margin-bottom: 10px;'
            ),
            actionButton(
              inputId = 'cell.line.search', 
              label = 'Find cell lines'
            ),
            actionButton(
              inputId = 'clear.suggestion', 
              label = 'Clear'
            ),
            br(), br(),
            htmlOutput(outputId = 'cell.model.list')
          ))
          
        ),
        
        ### main panel displaying outputs ======================================
        column(
          8,
          uiOutput('plt.panels')
        )
      )
    )
  )
)


# SERVER FUNCTION ##############################################################

server <- function(input, output, session) {
  
  output$plt.rec.anatogram <- renderPlot(NULL)
  output$plt.rec.potential <- renderPlot(NULL)
  output$plt.cell.paths <- renderPlot(NULL)
  
  updateSelectizeInput(
    session, inputId = 'lig.name', server = TRUE,
    choices = lig.sel, selected = lig.sel[1]
  )
  
  ## navigate to and from main page ============================================
  observeEvent(input$continue, {
    hide('welcome.page')
    show('architect')
  })
  
  observeEvent(input$return, {
    hide('architect')
    show('welcome.page')
  })
  
  ## show optional panels ======================================================
  observeEvent(ignoreInit = TRUE, input$show.panel1, {
    toggle(id = 'add.data')
  })
  
  observeEvent(ignoreInit = TRUE, input$show.panel2, {
    toggle(id = 'custom.expression')
  })
  
  observeEvent(ignoreInit = TRUE, input$show.panel3, {
    toggle(id = 'suggest.model')
  })
  
  ## record added nodes ========================================================
  rv <- reactiveValues(
    user.file = NULL, 
    tar.add = c(),
    co.add = data.frame(rec.name = c(), co.name = c()),
    plotted = c()
  )

  ## update nested checkbox options ============================================
  purrr::map(seq_along(co.nested), ~ observeEvent(input[[names(co.nested)[[.x]]]], {
    
    if (input[[names(co.nested)[[.x]]]]) {
      updateCheckboxGroupInput(
        session, inputId = paste0(names(co.nested)[[.x]], '_co'), label = NULL,
        choices = purrr::pluck(co.nested[[.x]]),
        selected = purrr::pluck(co.nested[[.x]])
      )
    } else {
      updateCheckboxGroupInput(
        session, inputId = paste0(names(co.nested)[[.x]], '_co'), label = NULL,
        choices = purrr::pluck(co.nested[[.x]]),
        selected = NULL
      )
    }
    
  })
  )
  
  ## update nested checkbox output =============================================
  path.name <- eventReactive(unlist(
    purrr::map(paste0(names(co.nested), '_co'), ~ input[[.x]])), {
      unlist(purrr::map(paste0(names(co.nested), '_co'), ~ input[[.x]]))
    })
  
  ## update receptor data: node info ===========================================
  rec.info <- eventReactive(
    list(
      input$rec.name, 
      input$lig.name, 
      path.name(),
      rv$tar.add, 
      input$begintabId
    ), 
    {
      if (input$begintabId == 'tab.query.receptor') {
        nodes.valid[nodes.valid$node_id == input$rec.name,]
      } else if (input$begintabId == 'tab.query.ligand') {
        rec.names <- unique(
          edges.valid$node2.name[
            edges.valid$node1.name == input$lig.name &
              edges.valid$node2.name %in% rec.all &
              edges.valid$edge.type == 'GPCR/ligand'
          ]
        )
        nodes.valid[nodes.valid$node_id %in% c(rec.names, rv$tar.add),]
      } else if (!is.null(path.name())) {
        rec.names <- unique(c(
          edges.valid$node1.name[
            edges.valid$node2.name %in% path.name() &
              edges.valid$node1.name %in% rec.all &
              edges.valid$edge.type == 'GPCR/Gα'],
          edges.valid$node2.name[
            edges.valid$node1.name %in% path.name() &
              edges.valid$node2.name %in% rec.all &
              edges.valid$edge.type %in% c('GPCR/RAMP', 'GPCR/arrestin')]
        ))
        nodes.valid[nodes.valid$node_id %in% c(rec.names, rv$co.add$rec.name),]
      }
    })
  
  ## update receptor data: potential network edges =============================
  edges.rec <- eventReactive(
    list(
      rec.info(), 
      rv$co.add, 
      input$rec.data, 
      input$lig.data, 
      input$path.data
    ), 
    {
      if (input$begintabId != 'tab.query.pathway' | !is.null(path.name())) {
        
        rec.names <- rec.info()$node_id
        edges.dir <- edges.valid[
          edges.valid$node1.name %in% rec.names |
            edges.valid$node2.name %in% rec.names,
        ]
        
        if (input$begintabId %in% c('tab.query.receptor', 'tab.query.pathway')) {
          if (input$rec.data == data.options[2]) {
            edges.prot <- edges.raw[
              (edges.raw$node1.name %in% rec.names | edges.raw$node2.name %in% rec.names) &
                !is.na(edges.raw$weight.value),
            ]
            edges.prot <- edges.prot[!duplicated(edges.prot[, 1:2]),]
            
            edges.prot$sources.all <- ''
            edges.prot$assay.support.info <- sapply(
              1:nrow(edges.prot),
              function(x) {
                all.data <- edges.raw$weight.value[
                  edges.raw$node1.name == edges.prot$node1.name[x] &
                    edges.raw$node2.name == edges.prot$node2.name[x]
                ]
                return(paste0(
                  sum(!is.na(all.data)), '/', length(all.data)
                ))
              }
            )
            
            edges.dir <- rbind.fill(
              edges.prot,
              edges.dir[edges.dir$edge.type == 'GPCR/ligand',]
            )
          }
          edges.dir <- edges.dir[
            edges.dir$node1.type != 'exogenous' & edges.dir$edge.type != 'GPCR/arrestin/GRK',
          ]
        } else if (input$begintabId == 'tab.query.ligand') {
          if (input$lig.data == data.options[2]) {
            edges.prot <- edges.raw[
              (edges.raw$node1.name %in% rec.names | edges.raw$node2.name %in% rec.names) &
                !is.na(edges.raw$weight.value),
            ]
            edges.dir <- rbind.fill(
              edges.prot[!duplicated(edges.prot[, 1:2]),],
              edges.dir[edges.dir$edge.type == 'GPCR/ligand',]
            )
          }
          edges.dir <- edges.dir[
            (edges.dir$edge.type != 'GPCR/ligand' | edges.dir$node1.name == input$lig.name) &
              edges.dir$edge.type != 'GPCR/arrestin/GRK',
          ]
          # link additional targets
          if (length(rv$tar.add) > 0) {
            edges.tar <- data.frame(
              node1.name = input$lig.name,
              node2.name = rv$tar.add
            )
            edges.dir <- rbind.fill(edges.dir, edges.tar)
          }
        }
        
        list.ga <- edges.dir$node2.name[edges.dir$edge.type == 'GPCR/Gα']
        edges.sec <- edges.valid[
          edges.valid$node2.name %in% list.ga & edges.valid$edge.type == 'Gα/RGS',
        ]
        edges.rec <- rbind(edges.dir, edges.sec)
        
        # label primary Gα coupling (GtoPdb)
        if ('GPCR/Gα' %in% edges.rec$edge.type) {
          edges.rec$primary <- sapply(
            1:nrow(edges.rec),
            function(x) map.fam[edges.rec$node2.name[x]] %in% unlist(
              strsplit(nodes.info$primary.coupling[
                nodes.info$node_id == edges.rec$node1.name[x]], ', '))
          )
        } else {
          edges.rec$primary <- FALSE
        }
        
        # create supplementary edges
        if (nrow(rv$co.add) > 0) {
          for (rec in unique(rv$co.add$rec.name)) {
            co.add <- rv$co.add[rv$co.add$rec.name == rec,]
            
            co.ga <- co.add$co.name[substr(co.add$co.name, 1, 3) == 'GNA']
            co.reg <- co.add$co.name[substr(co.add$co.name, 1, 3) %in% c('RAM', 'ARR')]
            
            # add Gα and RGS interactions
            if (length(co.ga) > 0) {
              edges.ga <- data.frame(
                node1.name = rec, node2.name = co.ga, edge.type = 'GPCR/Gα'
              )
              edges.rec <- rbind.fill(edges.rec, edges.ga)
              
              edges.rgs <- edges.valid[
                edges.valid$node2.name %in% co.ga & edges.valid$edge.type == 'Gα/RGS',
              ]
              if (nrow(edges.rgs) > 0) {
                edges.rec <- rbind.fill(edges.rec, edges.rgs)
              }
            }
            
            # add arrestin and/or RAMP regulation
            if (length(co.reg) > 0) {
              edges.reg <- data.frame(node1.name = co.reg, node2.name = rec)
              edges.rec <- rbind.fill(edges.rec, edges.reg)
            }
          }
        }
        
        if (input$begintabId == 'tab.query.pathway') {
          edges.rec <- edges.rec[
            edges.rec$node1.name %in% path.name() |
              edges.rec$node2.name %in% path.name(),
          ]
        }
        
        edges.rec$node1.name2 <- edges.rec$node1.name
        edges.rec$node2.name2 <- edges.rec$node2.name
        return(edges.rec)
      }
    })
  
  ## update network nodes ======================================================
  nodes.rec <- eventReactive(edges.rec(), {
    nodes.rec <- nodes.valid[
      nodes.valid$node_id %in% 
        unique(c(edges.rec()$node1.name, edges.rec()$node2.name)),
    ]
    if (input$begintabId != 'tab.query.pathway') {
      nodes.rec$class[
        nodes.rec$node_id %in% c(rec.info()$node_id, rv$co.add$rec.name)
      ] <- 'GPCR'
    }
    return(nodes.rec)
  })
  
  ## update pathway layout =====================================================
  layout.pathway <- eventReactive(nodes.rec(), {
    if (input$begintabId != 'tab.query.pathway') {
      GPCR_network_layout(nodes.rec(), small.network = T)
    } else {
      GPCR_network_layout(nodes.rec(), rec.col.max = 12, margin.y = 0.75)
    }
  })
  
  ## update receptor distribution ==============================================
  rec.dis <- eventReactive(rec.info(), {
    if (input$begintabId != 'tab.query.pathway') {
      rec.cells <- unique(unlist(strsplit(rec.info()$cell_type, ', ')))
      rec.tissues <- sapply(strsplit(rec.cells, ': '), `[`, 1)
      
      df.anatogram$cell.count <- sapply(
        df.anatogram$tissues.22, function(x) sum(rec.tissues == x)
      )
      df.anatogram$value <- df.anatogram$cell.count
      return(df.anatogram)
    }
  })
  
  ## update signal diversity ===================================================
  sig.div <- eventReactive(nodes.rec(), {
    if (input$begintabId != 'tab.query.pathway') {
      rec.cells <- unique(unlist(strsplit(rec.info()$cell_type, ', ')))
      rec.cells <- rec.cells[order(rec.cells)]
      
      df.paths <- c()
      for (rec.cell in rec.cells) {
        nodes.expressed <- nodes.rec()$node_id[grep(rec.cell, nodes.rec()$cell_type)]
        edges.expressed <- edges.rec()[
          edges.rec()$node1.name %in% nodes.expressed & 
            edges.rec()$node2.name %in% nodes.expressed,
        ]
        
        nodes.ga.valid <- unique(
          edges.expressed$node2.name[edges.expressed$edge.type == 'GPCR/Gα']
        )
        nodes.ga.valid <- nodes.ga.valid[order(nodes.ga.valid)]
        
        nodes.rgs.valid <- unique(
          edges.expressed$node1.name[
            edges.expressed$node2.name %in% nodes.ga.valid &
              edges.expressed$edge.type == 'Gα/RGS'
          ]
        )
        
        nodes.co.valid <- nodes.rec()$node_id[
          nodes.rec()$node_id %in% c(nodes.ga.valid, nodes.rgs.valid) |
            (nodes.rec()$node_id %in% nodes.expressed &
               nodes.rec()$interactor %in% c('β-arrestin', 'RAMP'))
        ]
        nodes.co.valid <- nodes.co.valid[order(nodes.co.valid)]
        
        temp <- data.frame(
          cell = rec.cell,
          tissue = strsplit(rec.cell, ': ')[[1]][1],
          ga.string = toString(nodes.ga.valid),
          path.string = toString(nodes.co.valid)
        )
        df.paths <- rbind(df.paths, temp)
      }
      
      sig.div <- rec.dis()
      sig.div$ga.count <- sapply(
        sig.div$tissues.22, 
        function(x) length(unique(
          df.paths$ga.string[df.paths$tissue == x & df.paths$ga.string != '']
        ))
      )
      sig.div$path.count <- sapply(
        sig.div$tissues.22, 
        function(x) length(unique(
          df.paths$path.string[df.paths$tissue == x & df.paths$path.string != '']
        ))
      )
      sig.div$value <- sig.div$path.count
      return(sig.div)
    }
  })
  
  ## read expression data from user ============================================
  observeEvent(input$uploaded, {
    req(input$uploaded)
    
    # check extension
    if (tolower(tools::file_ext(input$uploaded$name)) != 'csv') {
      output$upload.error <- renderUI({
        HTML('<font color="#bd624c">Could not read file, please ensure it is in CSV format.</font>')
      })
      rv$user.file <- NULL
      return(NULL)
    }
    
    # attempt to read uploaded file
    df <- tryCatch({
      suppressWarnings(
        read.csv(input$uploaded$datapath, stringsAsFactors = FALSE)
      )
    }, error = function(e) {
      output$upload.error <- renderUI({
        HTML('<font color="#bd624c">Could not read file, please ensure it is in CSV format.</font>')
      })
      rv$user.file <- NULL
      return(NULL)
    })
    
    if (is.null(df)) return(NULL)
    
    # check for required columns
    names(df) <- tolower(names(df))
    user.columns <- names(df)
    
    required.groups <- list(
      "'Cell' or 'Condition'" = c('cell', 'condition'),
      "'Gene' or 'UniProt'" = c('gene', 'uniprot')
    )
    
    missing.groups <- names(required.groups)[
      !sapply(required.groups, function(x) any(x %in% tolower(names(df))))
    ]
    
    if (length(missing.groups) > 0) {
      output$upload.error <- renderUI({
        HTML(paste0(
          '<font color="#bd624c">Required column(s) not found: ', 
          paste(missing.groups, collapse = ' and '), '.</font>'
        ))
      })
      rv$user.file <- NULL
      return(NULL)
    }
    
    # check for data entries
    if (nrow(df) == 0) {
      output$upload.error <- renderUI({
        HTML('<font color="#bd624c">No data entry found, please check your file.</font>')
      })
      rv$user.file <- NULL
      return(NULL)
    }
    
    # success
    user.context <- user.columns[user.columns %in% c('cell', 'condition')][1]
    user.node.id <- user.columns[user.columns %in% c('gene', 'uniprot')][1]
    user.num.col <- user.columns[user.columns %in% c('tpm', 'value')][1]

    print.context <- ifelse('cell' %in% user.columns, 'Cell', 'Condition')
    print.id.type <- ifelse('gene' %in% user.columns, 'Gene', 'UniProt')
    
    # check gene name or UniProt id against reference data
    if (user.node.id == 'gene') {
      matched <- sum(df$gene %in% pathway.proteins$hgnc_symbol)
    } else if (user.node.id == 'uniprot') {
      matched <- sum(df$uniprot %in% pathway.proteins$uniprot_gn_id)
    }
    
    if (matched == 0) {
      output$upload.error <- renderUI({
        HTML(paste0(
          "<font color='#44546a'>Thank you. Upload Successful. Using <i>", 
          print.id.type, "</i> as node identifier.<br><br>",
          "However, no entry could be matched to our reference data for ",
          "GPCR pathway proteins. Please check your file.</font>"
        ))
      })
      rv$user.file <- NULL
      return(NULL)
    }
    
    # if quantitative data provided
    if (!is.na(user.num.col)) {
      print.num.col <- paste0('A ', ifelse(
        'tpm' %in% user.columns, '<i>TPM</i>', '<i>Value</i> '))
      
      df[[user.num.col]] <- suppressWarnings(as.numeric(df[[user.num.col]]))
      non.numeric <- sum(is.na(df[[user.num.col]]))
      
      if (non.numeric > 0) {
        numeric.note <- paste0(
          ' However, ', non.numeric,
          ' non-numeric entr', ifelse(non.numeric == 1, 'y is', 'ies were'),
          ' excluded.'
        )
      } else {
        numeric.note <- ''
      }
      
      df <- unique(df[
        !is.na(df[[user.num.col]]), c(user.context, user.node.id, user.num.col)])
      
      if (any(duplicated(df[, c(user.context, user.node.id)]))) {
        duplicate.note <- ' For duplicate entries, only the first value will be considered.'
      } else {
        duplicate.note <- ''
      }
      
      rv$user.file <- df[!duplicated(df[, c(user.context, user.node.id)]),]
      
      # user data columns: context, gene/uniprot, (value)
      colnames(rv$user.file) <- c('context', user.node.id, 'value')
      
    } else {
      print.num.col <- 'No <i>TPM</i> or <i>Value</i> '
      numeric.note <- ''
      duplicate.note <- ''
      
      rv$user.file <- unique(df[, c(user.context, user.node.id)])
      colnames(rv$user.file) <- c('context', user.node.id)
    }
    
    output$upload.error <- renderUI({
      HTML(paste0(
        "<font color='#44546a'>Thank you. Upload Successful. Using <i>", 
        print.context, "</i> as the context and <i>", 
        print.id.type, "</i> as node identifier.<br><br>",
        print.num.col, "</i> column is found.", 
        numeric.note, duplicate.note, "<br><br>",
        "Please use the 'Custom' tab above to explore signalling in the specified context(s).</font>"
      ))
    })

  })
  
  
  ## update tissue and cell line options =======================================
  observeEvent(list(rec.info(), path.name(), rv$user.file), {
    
    if (input$begintabId != 'tab.query.pathway' | !is.null(path.name())) {
      
      if (input$begintabId %in% c('tab.query.receptor', 'tab.query.ligand')) {
        scope <- rec.info()
      } else {
        scope <- nodes.valid[nodes.valid$node_id %in% path.name(),]
      }
      
      if (nrow(scope) > 0) {
        tissue.sel <- unique(unlist(strsplit(scope$tissue31, ', ')))
        tissue.sel <- gsub('pbmc', 'PBMC', tissue.sel)
        tissue.sel <- gsub('esophagus', 'oesophagus', tissue.sel)
        tissue.sel <- tissue.sel[order(tissue.sel)]
        updateSelectInput(session, 'tissue.name', 
                          choices = tissue.sel)
        
        cell.line.sel <- unique(unlist(strsplit(scope$cell_line, ', ')))
        cell.line.sel <- cell.line.sel[order(cell.line.sel)]
        updateSelectizeInput(
          session, inputId = 'cell.line.name', server = TRUE,
          choices = cell.line.sel, selected = cell.line.sel[1]
        )
        
        cell.line.sel2 <- cell.lines.1206[!(cell.lines.1206 %in% cell.line.sel)]
        updateSelectizeInput(
          session, inputId = 'cell.line.name2', server = TRUE,
          choices = cell.line.sel2, selected = ''
        )
        
        # update custom context options from user data where available
        if (!is.null(rv$user.file)) {
          df <- rv$user.file
          
          user.cell.all <- unique(df$context)
          
          if ('gene' %in% names(df)) {
            user.cell.sel <- unique(df$context[df$gene %in% scope$hgnc_symbol])
          } else if ('uniprot' %in% names(df)) {
            user.cell.sel <- unique(df$context[df$uniprot %in% scope$uniprot_gn_id])
          }
          
          user.cell.sel2 <- user.cell.all[!user.cell.all %in% user.cell.sel]
          
          updateSelectizeInput(
            session, inputId = 'user.cell.name', server = TRUE,
            choices = user.cell.sel, selected = user.cell.sel[1]
          )
          
          updateSelectizeInput(
            session, inputId = 'user.cell.name2', server = TRUE,
            choices = user.cell.sel2, 
            selected = if (length(user.cell.sel) == 0) user.cell.sel2[1] else ''
          )
        }
        
      }
    }
  })
  
  ## update cell type option ===================================================
  observeEvent(list(rec.info(), path.name(), input$tissue.name), {
    
    if (input$begintabId != 'tab.query.pathway' | !is.null(path.name())) {
      
      if (input$begintabId %in% c('tab.query.receptor', 'tab.query.ligand')) {
        scope <- rec.info()
      } else {
        scope <- nodes.valid[nodes.valid$node_id %in% path.name(),]
      }
      
      if (nrow(scope) > 0) {
        cell.type.full <- unique(unlist(strsplit(scope$cell_type, ', ')))
        cell.type.full <- cell.type.full[
          grep(tolower(gsub('oesophagus', 'esophagus', input$tissue.name)), 
               cell.type.full)]
        
        cell.type.sel <- unique(sapply(strsplit(cell.type.full, ': '), `[`, 2))
        cell.type.sel <- gsub('t-', 'T-', cell.type.sel)
        cell.type.sel <- gsub('b-', 'B-', cell.type.sel)
        cell.type.sel <- gsub('nk-', 'NK ', cell.type.sel)
        cell.type.sel <- gsub('hofbauer', 'Hofbauer', cell.type.sel)
        cell.type.sel <- gsub('kupffer', 'Kupffer', cell.type.sel)
        cell.type.sel <- gsub('langerhans', 'Langerhans', cell.type.sel)
        cell.type.sel <- gsub('leydig', 'Leydig', cell.type.sel)
        cell.type.sel <- gsub('muller', 'Muller', cell.type.sel)
        cell.type.sel <- gsub('schwann', 'Schwann', cell.type.sel)
        cell.type.sel <- gsub('sertoli', 'Sertoli', cell.type.sel)
        
        updateSelectInput(session, inputId = 'cell.type.name', choices = cell.type.sel)
      }
    }
  })
  
  ## clear alternative cell line option ========================================
  observeEvent(input$cell.line.name, {
    if (!is.null(input$cell.line.name)) {
      updateSelectizeInput(session, inputId = 'cell.line.name2', selected = '') 
    }
  })
  observeEvent(input$cell.line.name2, {
    if (!is.null(input$cell.line.name2)) {
      updateSelectizeInput(session, inputId = 'cell.line.name', selected = '') 
    }
  })
  
  ## clear alternative custom option ===========================================
  observeEvent(input$user.cell.name, {
    if (!is.null(input$user.cell.name)) {
      updateSelectizeInput(session, inputId = 'user.cell.name2', selected = '') 
    }
  })
  observeEvent(input$user.cell.name2, {
    if (!is.null(input$user.cell.name2)) {
      updateSelectizeInput(session, inputId = 'user.cell.name', selected = '') 
    }
  })
  
  ## update network nodes expressed in cell ====================================
  nodes.cell <- eventReactive(
    list(
      input$cell.type.name, 
      input$cell.line.name, 
      input$cell.line.name2, 
      input$user.cell.name, 
      input$user.cell.name2, 
      input$celltabId, 
      nodes.rec()
      ), 
    {
      if (input$celltabId == 'tab.cell.type') {
        cell.type.full <- paste(input$tissue.name, input$cell.type.name, sep = ': ')
        cell.type.full <- gsub('NK ', 'nk-', cell.type.full)
        cell.type.full <- gsub('oesophagus', 'esophagus', cell.type.full)
        nodes.cell <- nodes.rec()[
          grep(tolower(cell.type.full), nodes.rec()$cell_type),
        ]
        
      } else if (input$celltabId == 'tab.cell.line') {
        if (!is.null(input$cell.line.name)) {
          cell.line.name <- input$cell.line.name
        } else {
          cell.line.name <- input$cell.line.name2
        }
        nodes.cell <- nodes.rec()[
          grep(paste0('\\Q', cell.line.name, '\\E(, |$)'), nodes.rec()$cell_line),
        ]
        
      } else if (input$celltabId == 'tab.cell.custom' & !is.null(rv$user.file)) {
        if (!is.null(input$user.cell.name)) {
          user.cell.name <- input$user.cell.name
        } else {
          user.cell.name <- input$user.cell.name2
        }
        
        user.context <- rv$user.file[rv$user.file$context == user.cell.name,]
        
        if ('gene' %in% names(user.context)) {
          nodes.cell <- nodes.rec()[nodes.rec()$hgnc_symbol %in% user.context$gene,]
        } else if ('uniprot' %in% names(user.context)) {
          nodes.cell <- nodes.rec()[nodes.rec()$uniprot_gn_id %in% user.context$uniprot,]
        }
      }
      
      return(nodes.cell)
    })
  
  ## target addition option ====================================================
  observeEvent(rec.info(), {
    if (input$begintabId == 'tab.query.ligand') {
      updateSelectInput(
        session, 'add.tar', 
        choices = rec.sel2[!(rec.sel2 %in% rec.info()$node_id)]
      ) 
    }
  })
  
  ## update added targets ======================================================
  observeEvent(input$update.tar, {
    if (!(input$add.tar %in% rv$tar.add)) {
      rv$tar.add <- c(rv$tar.add, input$add.tar)
      add.tar.sel <- rec.sel2[
        !(rec.sel2 %in% rec.info()$node_id) & !(rec.sel2 %in% rv$tar.add)
      ]
      updateSelectInput(session, 'add.tar', choices = add.tar.sel)
      output$added.tar.list <- renderText({isolate(
        toString(rv$tar.add)
      )})
    }
  })
  
  ## clear added targets =======================================================
  observeEvent(list(input$reset.tar, input$lig.name), {
    rv$tar.add <- c()
    updateSelectInput(
      session, 'add.tar', 
      choices = rec.sel2[!(rec.sel2 %in% rec.info()$node_id)]
    )
    output$added.tar.list <- renderText({isolate(
      toString(rv$tar.add)
    )})
  })
  
  ## node addition options =====================================================
  observeEvent(list(edges.rec(), path.name()), {
    
    if (input$begintabId %in% c('tab.query.receptor', 'tab.query.ligand')) {
      rec.choices <- rec.info()$node_id
    } else {
      edges.rec <- edges.rec()
      rec.list <- c(
        edges.rec$node1.name[edges.rec$node1.name %in% rec.all],
        edges.rec$node2.name[edges.rec$node2.name %in% rec.all]
      )
      rec.counts <- table(rec.list)
      rec.full <- names(rec.counts)[rec.counts == length(path.name())]
      rec.choices <- setdiff(rec.all, rec.full)
    }
    
    updateSelectInput(session, 'add.for', choices = rec.choices)

  })
  
  observeEvent(list(edges.rec(), path.name(), input$add.for), {
      
    edges.rec <- edges.rec()[
      edges.rec()$node1.name == input$add.for | 
        edges.rec()$node2.name == input$add.for,
    ]
    nodes.ids <- unique(c(edges.rec$node1.name, edges.rec$node2.name))
    
    if (input$begintabId %in% c('tab.query.receptor', 'tab.query.ligand')) {
      add.node.sel <- nodes.co[!(nodes.co %in% nodes.ids)]
      
      if (input$add.for == 'CALCR|RAMP3') {
        add.node.sel <- add.node.sel[add.node.sel != 'RAMP3']
      }
    } else {
      add.node.sel <- path.name()[!(path.name() %in% nodes.ids)]
    }
    
    updateSelectInput(session, 'add.node', choices = add.node.sel)

  })
  
  ## update added nodes ========================================================
  observeEvent(input$update.data, {
    if (input$begintabId != 'tab.query.pathway' | !is.null(path.name())) {
      
      co.add <- rv$co.add[rv$co.add$rec.name == input$add.for,]
      if (!(input$add.node %in% co.add$co.name)) {
        rv$co.add <- rbind(rv$co.add, data.frame(
          rec.name = input$add.for, co.name = input$add.node))
        
        edges.rec <- edges.rec()[
          edges.rec()$node1.name == input$add.for |
            edges.rec()$node2.name == input$add.for,
        ]
        nodes.ids <- unique(c(edges.rec$node1.name, edges.rec$node2.name))
        
        if (input$begintabId %in% c('tab.query.receptor', 'tab.query.ligand')) {
          add.node.sel <- nodes.co[
            !(nodes.co %in% nodes.ids) & !(nodes.co %in% co.add$co.name)
          ]
          
          if (input$add.for == 'CALCR|RAMP3') {
            add.node.sel <- add.node.sel[add.node.sel != 'RAMP3']
          }
        } else {
          add.node.sel <- path.name()[
            !path.name() %in% c(nodes.ids, co.add$co.name)]
        }
        
        updateSelectInput(session, 'add.node', choices = add.node.sel)
        output$added.node.list <- renderText({isolate(
          toString(paste(rv$co.add$rec.name, rv$co.add$co.name, sep = ':'))
        )})
      }
    }
  })
  
  ## clear added nodes =========================================================
  observeEvent(list(rec.info(), path.name(), input$reset.data), {
    rv$co.add <- data.frame(rec.name = c(), co.name = c())
    
    edges.rec <- edges.rec()[
      edges.rec()$node1.name == input$add.for |
        edges.rec()$node2.name == input$add.for,
    ]
    nodes.ids <- unique(c(edges.rec$node1.name, edges.rec$node2.name))
    
    if (input$begintabId %in% c('tab.query.receptor', 'tab.query.ligand')) {
      add.node.sel <- nodes.co[!(nodes.co %in% nodes.ids)]
      
      if (input$add.for == 'CALCR|RAMP3') {
        add.node.sel <- add.node.sel[add.node.sel != 'RAMP3']
      }
    } else {
      add.node.sel <- path.name()[!(path.name() %in% nodes.ids)]
    }
    
    updateSelectInput(session, 'add.node', choices = add.node.sel)

    output$added.node.list <- renderText({isolate(
      toString(paste(rv$co.add$rec.name, rv$co.add$co.name, sep = ':'))
    )})
  })
  
  ## find cell lines for reconstituting receptor signalling ====================
  observeEvent(input$cell.line.search, {
    
    if (input$celltabId %in% c('tab.cell.type', 'tab.cell.custom')) {
      
      if (
        input$celltabId == 'tab.cell.type' |
        (
          input$celltabId == 'tab.cell.custom' & !is.null(rv$user.file) & 
          (!is.null(input$user.cell.name) | !is.null(input$user.cell.name2))
        )
      ) {
        
        nodes.rec <- nodes.rec()
        nodes.cell <- nodes.cell()
        
        co.functional <- nodes.rec$node_id[nodes.rec$interactor %in% interactors]
        co.expressed <- nodes.cell$node_id[nodes.cell$interactor %in% interactors]
        
        # experimentally supported nodes that are absent in the selected context
        # i.e. undesirable when searching for matching cell line profiles
        co.absent <- setdiff(co.functional, co.expressed)
        
        groups.expressed <- unique(nodes.cell$interactor[
          nodes.cell$interactor %in% interactors
        ])
        
        if (any(groups.expressed != 'RGS')) {
          
          # cell lines with matching Gα subtypes, β-arrestin, RAMP, and RGS
          matched.df <- c()
          for (group in groups.expressed) {
            group.functional <- nodes.rec$node_id[nodes.rec$interactor == group]
            group.expressed <- nodes.cell$node_id[nodes.cell$interactor == group]
            group.absent <- setdiff(group.functional, group.expressed)
            
            cell.lines.joined <- nodes.valid$cell_line[
              nodes.valid$node_id %in% group.expressed
            ]
            cell.lines.strsplit <- unlist(strsplit(cell.lines.joined, ', '))
            cell.lines.counts <- table(cell.lines.strsplit)
            
            # keep only cell lines expressing all required nodes
            cell.lines.keep <- names(cell.lines.counts[
              cell.lines.counts == length(group.expressed)
            ])
            
            if (length(cell.lines.keep) > 0) {
              # exclude cell lines expressing interactors that should be absent
              cell.lines.exclude <- unique(unlist(
                strsplit(nodes.valid$cell_line[nodes.valid$node_id %in% group.absent], ', ')
              ))
              cell.lines.keep <- setdiff(cell.lines.keep, cell.lines.exclude)
            }
            
            if (length(cell.lines.keep) > 0) {
              suggestion <- toString(cell.lines.1206[cell.lines.1206 %in% cell.lines.keep])
            } else {
              suggestion <- 'None'
            }
            
            matched.df <- rbind(matched.df, data.frame(group, suggestion))
          }
          
          # cell lines with matching Gα subtypes and β-arrestin and RAMP profiles
          if (!any(matched.df$group != 'RGS' & matched.df$suggestion == 'None')) {
            
            matched.all <- unlist(strsplit(matched.df$suggestion[
              matched.df$group != 'RGS' & 
                matched.df$suggestion != 'None'
            ], ', '))
            matched.counts <- table(matched.all)
            matched.full <- names(matched.counts)[matched.counts == sum(matched.df$group != 'RGS')]
            
            # cell lines expressing full signalling machinery (excluding RGS)
            if (length(matched.full) > 0) {
              
              suggested.full <- toString(cell.lines.1206[cell.lines.1206 %in% matched.full])
              suggested.ga <- NA
              
              result.rgs <- matched.df$suggestion[matched.df$group == 'RGS']
              
              # for contexts where RGS regulation is involved
              if (length(result.rgs) > 0) {
                
                # cell lines with matching RGS profile
                if (result.rgs != 'None') {
                  
                  matched.rgs.counts <- table(c(matched.full, unlist(strsplit(result.rgs, ', '))))
                  matched.rgs.full <- names(matched.rgs.counts)[matched.rgs.counts == 2]
                  
                  # cell lines expressing full configuration including RGS
                  if (length(matched.rgs.full) > 0) {
                    suggested.rgs <- toString(cell.lines.1206[
                      cell.lines.1206 %in% matched.rgs.full
                    ])
                  } else {
                    suggested.rgs <- paste(
                      'No cell line found with fully matching signalling machinery', 
                      'and RGS profile.'
                    )
                  }
                  
                } else {
                  suggested.rgs <- 'No cell line found with matching RGS profile.'
                }
                
              } else {
                suggested.rgs <- NA
              }
              
            } else {
              
              matched.config <- matched.df$group[
                matched.df$group != 'RGS' & matched.df$suggestion != 'None'
              ]
              
              # cell lines with matching Gα subtypes
              if ('Gα' %in% matched.config) {
                
                result.ga <- matched.df$suggestion[matched.df$group == 'Gα']
                
                # cell lines with matching Gα subtypes and β-arrestin or RAMP
                if (length(matched.config) > 2) {
                  
                  suggested.ga <- ''
                  
                  for (matched.group in c('β-arrestin', 'RAMP')) {
                    
                    result.add <- matched.df$suggestion[matched.df$group == matched.group]
                    matched.add.counts <- table(
                      c(unlist(strsplit(result.ga, ', ')), unlist(strsplit(result.add, ', ')))
                    )
                    matched.comb <- names(matched.add.counts)[matched.add.counts == 2]
                    
                    if (length(matched.comb) > 0) {
                      suggested.comb <- paste0(
                        '<b>Matching Gα and ', matched.group, ' profiles:</b><br>',
                        toString(cell.lines.1206[cell.lines.1206 %in% matched.comb])
                      )
                      suggested.ga <- paste(
                        suggested.ga, suggested.comb, sep = '<br>'
                      )
                    }
                    
                  }
                  
                  suggested.ga <- ifelse(
                    suggested.ga == '', 
                    paste('<b>Matching Gα subtypes:</b>', result.ga, sep = '<br>'), 
                    suggested.ga
                  )
                  
                }
                
              }
              
              if (length(matched.config) == 2) {
                matched.config <- paste(matched.config, collapse = ' and ')
              } else if (length(matched.config) > 2) {
                matched.config <- paste(
                  paste(matched.config[-length(matched.config)], collapse = ', '), 
                  matched.config[length(matched.config)], sep = ', and '
                )
              }
              
              matched.config <- sub('Gα', 'Gα subtypes', matched.config)
              
              suggested.full <- paste0(
                'No cell line found with fully matching profile (', matched.config, ').'
              )
              suggested.rgs <- NA
              
            }

          } else {
            
            missing.config <- matched.df$group[
              matched.df$group != 'RGS' & matched.df$suggestion == 'None'
            ]
            
            result.ga <- matched.df$suggestion[matched.df$group == 'Gα']
            
            # cell lines with matching Gα subtypes
            if (length(result.ga) > 0 && result.ga != 'None') {
              
              matched.group <- setdiff(interactors, c('Gα', 'RGS', missing.config))
            
              # cell lines with matching Gα subtypes and β-arrestin or RAMP
              if (length(matched.group) > 0) {
                
                result.add <- matched.df$suggestion[matched.df$group == matched.group]
                matched.add.counts <- table(
                  c(unlist(strsplit(result.ga, ', ')), unlist(strsplit(result.add, ', ')))
                )
                matched.comb <- names(matched.add.counts)[matched.add.counts == 2]
                
                if (length(matched.comb) > 0) {
                  suggested.ga <- paste0(
                    '<b>Matching Gα and ', matched.group, ' profiles:</b><br>',
                    toString(cell.lines.1206[cell.lines.1206 %in% matched.comb])
                  )
                } else {
                  suggested.ga <- paste(
                    '<b>Matching Gα subtypes:</b>', result.ga, sep = '<br>'
                  )
                }
                  
              } else {
                suggested.ga <- paste(
                  '<b>Matching Gα subtypes:</b>', result.ga, sep = '<br>'
                )
              }
              
            } else {
              suggested.ga <- NA
            }
           
            if (length(missing.config) == 2) {
              missing.config <- paste(missing.config, collapse = ' or ')
            } else if (length(missing.config) > 2) {
              missing.config <- paste(
                paste(missing.config[-length(missing.config)], collapse = ', '), 
                missing.config[length(missing.config)], sep = ', or '
              )
            }
            
            suggested.full <- paste(
              'No cell line found with matching', missing.config, 'profile.'
            )
            suggested.rgs <- NA
             
          }
          
          print.suggestion <- c(
            paste('<b>Matching signalling machinery:</b>', suggested.full, sep = '<br>'),
            if (!is.na(suggested.rgs)) paste(
              '<b>Matching profile including RGS:</b>', suggested.rgs, sep = '<br>'
            ),
            if (!is.na(suggested.ga)) suggested.ga
          )
          
          output$cell.model.list <- renderUI({isolate(
            HTML(gsub('<br><br>', '<br>', paste(print.suggestion, collapse = '<br>')))
          )}) 
          
        } else {
          output$cell.model.list <- renderUI({isolate(
            HTML('<b>(No signalling information.)</b>')
          )})
        }
      }
    } else {
      output$cell.model.list <- renderUI({isolate(
        HTML('<font color="#bd624c">Please select a cell type or custom context.</font>')
      )})
    }
  })
  
  ## clear cell line suggestion ================================================
  observeEvent(list(
    input$clear.suggestion, 
    input$cell.type.name, 
    input$user.cell.name, 
    input$user.cell.name2, 
    nodes.rec()
  ), 
  {
    output$cell.model.list <- renderUI({isolate(
      ''
    )})
  })
  
  ## plot receptor signalling potential ========================================
  observeEvent(ignoreInit = TRUE, list(input$rec.show, input$lig.show, input$path.show), {
    
    if (input$begintabId != 'tab.query.pathway' | !is.null(path.name())) {
      
      if (input$begintabId == 'tab.query.receptor') {
        subject <- input$rec.name
        plot.title <- paste0('Endogenous signalling potential: ', subject)
        article <- 'the'
        edge.note <- paste0(
          '<br><br><font color="#44546a">',
          'For protein interactions assayed by multiple sources or methods, ',
          'the fraction of supporting assays is also provided; please hover over the connecting line.</font>'
        )
      } else if (input$begintabId == 'tab.query.ligand') {
        subject <- input$lig.name
        plot.title <- paste0('Signalling potential: ', subject)
        article <- 'a'
        edge.note <- ''
      } else {
        output$plt.rec.anatogram <- renderPlot(NULL)
        
        subject <- toString(path.name())
        plot.title <- 'Endogenous signalling potential'
        article <- 'a'
        edge.note <- ''
      }
      
      # clear cell plot if subject has changed
      if (length(rv$plotted) > 0) {
        if (subject != rv$plotted) {
          output$plt.cell.paths <- renderPlot(NULL)
          
          output$cell.type.others <- renderUI({isolate('')})
          output$cell.line.others <- renderUI({isolate('')})
        }
      }
      rv$plotted <- subject

      # construct network
      net.rec <- graph_from_data_frame(
        d = edges.rec()[, c(1:9, 12:15)], 
        vertices = nodes.rec()[, c(1:13, 18)], 
        directed = T
      )
      deg.rec <- degree(net.rec, mode = 'all')
      
      V(net.rec)$class <- factor(
        V(net.rec)$class, 
        levels = c(
          'class A', 'class B1', 'class B2', 'class C', 'class F', 'orphan', 
          'GPCR', 'Gα[s]', 'Gα[i/o]', 'Gα[q/11]', 'Gα[12/13]',
          'β-arrestin', 'RAMP', 'RGS', 'ligand'
        )
      )
      
      # remove species from endogenous ligand names
      V(net.rec)$label <- sub(' \\(human.*', '', V(net.rec)$name)
      
      # assign indices to alternate label positions
      V(net.rec)$index <- rowid(V(net.rec)$class)
      
      set.seed(1)
      output$plt.rec.potential <- renderPlot({isolate(
        ggraph(net.rec, layout = layout.pathway()) + 
          {if (input$begintabId %in% c('tab.query.receptor', 'tab.query.ligand')) list(
            geom_edge_link(
              aes(filter = (is.na(primary) | primary == FALSE)),
              width = 1, alpha = 0.5, colour = 'grey70',
              arrow = arrow(length = unit(4, 'mm')),
              start_cap = circle(2, 'mm'),
              end_cap = circle(2, 'mm')
            ),
            geom_edge_link(
              aes(filter = (!is.na(primary) & primary == TRUE)),
              width = 1.2, alpha = 0.5, colour = 'grey30',
              arrow = arrow(length = unit(4, 'mm')),
              start_cap = circle(2, 'mm'),
              end_cap = circle(2, 'mm')
            )
          )} +
          {if (input$begintabId == 'tab.query.pathway') list(
            geom_edge_link2(
              aes(colour = node.class), show.legend = FALSE,
              width = 1, alpha = 0.5, 
              arrow = arrow(length = unit(1, 'mm')), 
              start_cap = circle(2, 'mm'),
              end_cap = circle(2, 'mm')
            ),
            scale_edge_colour_manual(
              values = colour.key[as.character(unique(V(net.rec)$class))],
              labels = parse_labels,
              guide = guide_legend(title = NULL))
          )} +
          geom_node_point(
            aes(colour = class), 
            size = V(net.rec)$cell_type_num / (229 / node.size.max)
          ) +
          {if (input$begintabId %in% c('tab.query.receptor', 'tab.query.ligand')) list(
            geom_node_label(
              aes(
                label = label, colour = class, 
                filter = deg.rec > 0 & (class != 'ligand' | index %% 2 == 1)
              ), 
              family = typeface, show.legend = FALSE, fill = 'white', alpha = 0.5,
              size = 3, nudge_y = 0.12,
              label.padding = unit(0.1, 'lines'), label.r = unit(0.1, 'lines')
            ),
            geom_node_label(
              aes(
                label = label, colour = class, 
                filter = deg.rec > 0 & class == 'ligand' & index %% 2 == 0
              ), 
              family = typeface, show.legend = FALSE, fill = 'white', alpha = 0.5,
              size = 3, nudge_y = -0.12,
              label.padding = unit(0.1, 'lines'), label.r = unit(0.1, 'lines')
            ),
            ggtitle(
              plot.title,
              subtitle = paste0(
                'primary Gα families highlighted in dark grey\n',
                'size of protein nodes proportional to number of cell types expressing them'
              )
            )
          )} +
          {if (input$begintabId == 'tab.query.pathway') list(
            geom_node_label(
              aes(label = label, colour = class, filter = (deg.rec > 0)), 
              family = typeface, show.legend=FALSE, fill = 'white', alpha = 0.5,
              size = 3, nudge_y = 0.2,
              label.padding = unit(0.1, 'lines'), label.r = unit(0.1, 'lines')
            ),
            ggtitle(
              plot.title,
              subtitle = 'size of protein nodes proportional to number of cell types expressing them'
            )
          )} +
          xlim(min(layout.pathway()[, 1]), max(layout.pathway()[, 1]) + 0.15) +
          ylim(min(layout.pathway()[, 2]) - 0.1, max(layout.pathway()[, 2]) + 0.2) +
          theme_void() +
          theme(
            plot.title = element_text(hjust = 0.5, vjust = 0, size = 15, family = typeface),
            plot.subtitle = element_text(hjust = 0.5, vjust = 0, size = 12, family = typeface),
            legend.text = element_text(size = 15, family = typeface)
          ) +
          scale_colour_manual(
            values = colour.key[as.character(unique(V(net.rec)$class))],
            labels = parse_labels,
            guide = guide_legend(title = NULL)
          )
      )})
      
      # prepare node info upon hover
      plt.rec.nodes <- ggraph(net.rec, layout = layout.pathway())
      plt.rec.data <- plt.rec.nodes$data[
        plt.rec.nodes$data$class %in% 
          c('GPCR', 'class A', 'class B1', 'class B2', 'class C', 'class F', 'orphan'),
      ]
      
      # prepare edge info upon hover
      # enabled for receptor tab only, for clarity
      if (input$begintabId %in% c('tab.query.receptor')) {
        plt.prot.edges <- ggplot_build(
          ggraph(net.rec, layout = layout.pathway()) + 
          geom_edge_link(aes(
            filter = edge.type %in% c('GPCR/Gα', 'GPCR/arrestin', 'GPCR/RAMP') &
              !is.na(sources.all),
            label = ifelse(
              assay.support.info != '1/1',
              assay.support.info, '(single assay)'
            )
          ))
        )
        
        plt.edge.data <- data.frame(plt.prot.edges$data[[1]])
        
        match.nodes <- sapply(
          unique(plt.edge.data$group),
          function(x) {
            edge <- plt.edge.data[plt.edge.data$group == x,]
            nodes <- plt.rec.nodes$data$name[
              (plt.rec.nodes$data$x == edge$x[1] & plt.rec.nodes$data$y == edge$y[1]) |
                (plt.rec.nodes$data$x == edge$x[nrow(edge)] & plt.rec.nodes$data$y == edge$y[nrow(edge)])
            ]
            return(paste(nodes, collapse='/'))
          }
        )
        
        plt.edge.data$nodes <- match.nodes[plt.edge.data$group]
        
      } else {
        plt.edge.data <- NULL
      }
      
      output$hover.info <- renderUI({
        hover <- input$plt.hover
        
        node.point <- nearPoints(
          plt.rec.data, hover, xvar='x', yvar='y',
          threshold = 5, maxpoints = 1, addDist = TRUE
        )
        
        if (!is.null(plt.edge.data)) {
          edge.point <- nearPoints(
            plt.edge.data, hover, xvar='x', yvar='y',
            threshold = 5, maxpoints = 1, addDist = TRUE
          )
        } else {
          edge.point <- data.frame(x = numeric(), y = numeric())
        }
        
        if (nrow(node.point) == 0 && nrow(edge.point) == 0) return(NULL)
        
        # distance in pixels from bottom left of the plot 
        left.px <- hover$coords_css$x
        top.px <- hover$coords_css$y
        
        # background colour for semi-transparent label box
        # z-index to ensure displayed on top
        style <- paste0(
          'position: absolute; z-index: 100; 
          background-color: rgba(245, 245, 245, 0.6); padding: 10px 10px 0px 10px;',  # t r b l
          'left:', left.px + 2, 'px; top:', top.px + 2, 'px;'
        )
        
        if (nrow(node.point) > 0) {
          wellPanel(
            style = style,
            p(HTML(paste0(
              '<b>receptor: </b>', node.point$name, '<br>',
              '<b>coverage: </b>', round(
                nodes.info$frac.assayed.all[nodes.info$node_id == node.point$name], 2
              ), '<br>',
              '<b>consensus: </b>', round(
                nodes.info$replicability[nodes.info$node_id == node.point$name], 2
              )
            )))
          )
        } else if (nrow(edge.point) > 0) {
          wellPanel(
            style = style,
            p(HTML(paste0(
              '<b>interaction: </b>', edge.point$nodes, '<br>',
              '<b>assay support: </b>', edge.point$label
            )))
          )
        }
        
      })
      
      hover.note <- paste0(
        '<br><font color="#44546a">Please hover over ',
        article,
        ' receptor to see its data coverage and consensus scores, each with a maximum of 1.</font>',
        edge.note
      )
      
      if (input$begintabId == 'tab.query.receptor') {
        
        lig.names <- unique(edges.rec()$node1.name[
          edges.rec()$node2.name == input$rec.name & 
            edges.rec()$edge.type == 'GPCR/ligand'
        ])
        
        output$GtoP.ligs <- renderUI({isolate(
          HTML(paste(
            '<b>Ligand(s):</b>', 
            toString(sub(' \\(human.*', '', lig.names)), 
            hover.note, sep = '<br>'
          ))
        )})
      } else if (input$begintabId == 'tab.query.ligand') {
        tar.excl <- edges.excl[
          edges.excl$edge.type == 'GPCR/ligand' & 
            edges.excl$node1.name == input$lig.name,
        ]
        
        if (nrow(tar.excl) > 0) { # e.g. cannabidiol
          target.info <- paste(
            '<b>Showing signalling from:</b>', 
            toString(rec.info()$node_id), 
            '<b>Gα data unavailable for:</b>', 
            toString(unique(tar.excl$node2.name)),
            hover.note,
            sep = '<br>'
          )
        } else {
          target.info <- paste(
            '<b>Showing signalling from:</b>', 
            toString(rec.info()$node_id), 
            hover.note,
            sep = '<br>'
          )
        }
        
        output$target.list <- renderUI({isolate(
          HTML(target.info)
        )})
      }
    }
  })
  
  ## plot receptor signalling diversity ========================================
  observeEvent(ignoreInit = TRUE, list(input$rec.show, input$lig.show, input$path.show), {
    if (input$begintabId %in% c('tab.query.receptor', 'tab.query.ligand')) {
      sig.ga <- sig.div()
      sig.ga$value <- sig.ga$ga.count
      
      if (input$begintabId == 'tab.query.receptor') {
        title.rec <- input$rec.name
        colour.ana <- anatogram.scale1
      } else if (input$begintabId == 'tab.query.ligand') {
        title.rec <- 'target(s)'
        colour.ana <- anatogram.scale2
      }
      
      plt.rec.dis <- gganatogram(
        data = rec.dis(), fillOutline = '#d1d1d1', organism = 'human', fill = 'value'
      ) + 
        theme_void() +
        theme(
          plot.title = element_text(hjust = 0.5, vjust = -1, size = 15, family = typeface),
          legend.text = element_text(size = 12, family = typeface)
        ) +
        ggtitle(paste0('Cell types \nexpressing ', title.rec)) +
        scale_fill_gradient(
          low = 'white', high = colour.ana, breaks = integer_breaks(),
          guide = guide_colourbar('', barheight = 10, barwidth = 1)
        )
      
      plt.rec.ga <- gganatogram(
        data = sig.ga, fillOutline = '#d1d1d1', organism = 'human', fill = 'value'
      ) + 
        theme_void() +
        theme(
          plot.title = element_text(hjust = 0.5, vjust = -1, size = 15, family = typeface),
          legend.text = element_text(size = 12, family = typeface)
        ) +
        ggtitle('Gα coupling diversity') +
        scale_fill_gradient(
          low = 'white', high = colour.ana, breaks = integer_breaks(),
          guide = guide_colourbar('', barheight = 10, barwidth = 1)
        )
      
      plt.rec.div <- gganatogram(
        data = sig.div(), fillOutline = '#d1d1d1', organism = 'human', fill = 'value'
      ) + 
        theme_void() +
        theme(
          plot.title = element_text(hjust = 0.5, vjust = -1, size = 15, family = typeface),
          legend.text = element_text(size = 12, family = typeface)
        ) +
        ggtitle('Signal diversity') +
        scale_fill_gradient(
          low = 'white', high = colour.ana, breaks = integer_breaks(),
          guide = guide_colourbar('', barheight = 10, barwidth = 1)
        )
      
      output$plt.rec.anatogram <- renderPlot({isolate(
        ggarrange(plt.rec.dis, plt.rec.ga, plt.rec.div,ncol = 3, widths = c(1, 1, 1))
      )})
    }
  })
  
  ## plot pathways in selected cell ============================================
  observeEvent(ignoreInit = TRUE, list(
    input$cell.type.show, 
    input$cell.line.show, 
    input$user.cell.show
  ), 
  {
    # ensure cell type or cell line selected
    if (
      (input$celltabId == 'tab.cell.type' & !is.null(input$cell.type.name)) |
      (
        input$celltabId == 'tab.cell.line' & 
        (!is.null(input$cell.line.name) | !is.null(input$cell.line.name2))
      ) |
      (
        input$celltabId == 'tab.cell.custom' & !is.null(rv$user.file) & 
        (!is.null(input$user.cell.name) | !is.null(input$user.cell.name2))
      )
    ) {
      # ensure Gα subtype(s) selected
      if (input$begintabId != 'tab.query.pathway' | !is.null(path.name())) {
        
        # clear signalling potential plot if subject has changed
        if (input$begintabId == 'tab.query.receptor') {
          subject <- input$rec.name
        } else if (input$begintabId == 'tab.query.ligand') {
          subject <- input$lig.name
        } else {
          subject <- toString(path.name())
        }
        
        if (length(rv$plotted) > 0) {
          if (subject != rv$plotted) {
            output$plt.rec.potential <- renderPlot(NULL)
            output$plt.rec.anatogram <- renderPlot(NULL)
          }
        }
        rv$plotted <- subject
        
        nodes.rec <- nodes.rec()
        
        # set plot title and node size
        if (input$celltabId == 'tab.cell.type') {
          plot.title <- paste0(
            'Signalling in ', input$cell.type.name, ' (', input$tissue.name, ')'
          )
          
          cell.type.full <- paste(input$tissue.name, input$cell.type.name, sep = ': ')
          cell.type.full <- gsub('NK ', 'nk-', cell.type.full)
          cell.type.full <- gsub('oesophagus', 'esophagus', cell.type.full)
          
          # add mean nTPM
          nodes.rec$nTPM <- sapply(
            nodes.rec$node_id, 
            function(x) ntpm.cell.type$nTPM.mean[
              ntpm.cell.type$alt_name == x &
                ntpm.cell.type$tissue_cell_type == tolower(cell.type.full)
            ][1]
          )
          
          nTPM.cutoff <- input$nTPM.endo
          
        } else if (input$celltabId == 'tab.cell.line') {
          
          if (!is.null(input$cell.line.name)) {
            cell.line.name <- input$cell.line.name
          } else {
            cell.line.name <- input$cell.line.name2
          }
          
          plot.title <- paste0('Signalling in ', cell.line.name)
          
          # add nTPM data
          nodes.rec$nTPM <- sapply(
            nodes.rec$node_id, 
            function(x) ntpm.cell.line$nTPM[
              ntpm.cell.line$alt_name == x &
                ntpm.cell.line$cell_line == cell.line.name
            ][1]
          )
          
          nTPM.cutoff <- input$nTPM.model
          
        } else if (input$celltabId == 'tab.cell.custom') {
          
          if (!is.null(input$user.cell.name)) {
            user.cell.name <- input$user.cell.name
          } else {
            user.cell.name <- input$user.cell.name2
          }
          
          plot.title <- user.cell.name
          
          # add nTPM data
          user.context <- rv$user.file[rv$user.file$context == user.cell.name,]
          
          if ('value' %in% names(user.context)) {
            if ('gene' %in% names(user.context)) {
              nodes.rec$nTPM <- sapply(
                nodes.rec$hgnc_symbol, 
                function(x) user.context$value[user.context$gene == x][1]
              )
            } else if ('uniprot' %in% names(user.context)) {
              nodes.rec$nTPM <- sapply(
                nodes.rec$uniprot_gn_id, 
                function(x) user.context$value[user.context$uniprot == x][1]
              )
            }
            nTPM.cutoff <- input$user.level
          } else {
            nodes.rec$nTPM[nodes.rec$node_id %in% nodes.cell()$node_id] <- 0
            nTPM.cutoff <- 0
          }
          
        }
        
        expressed <- nodes.rec$node_id[
          nodes.rec$nTPM >= nTPM.cutoff & !is.na(nodes.rec$nTPM)
        ]

        if (length(expressed) > 0) {
          
          if (input$begintabId %in% c('tab.query.receptor', 'tab.query.ligand')) {
            net.cell <- graph_from_data_frame(
              d = edges.rec()[, c(1:9, 12:17)], 
              vertices = nodes.rec[, c(1:13, 18, ncol(nodes.rec))], 
              directed = T
            )
            
            V(net.cell)$node.size <- node.size.max
            
            layout.cell <- layout.pathway()
            layout.cell[, 2] <- layout.cell[, 2] + 0.7
            
            ymin <- -1.8
            ymax <- 1.35
            
            label.shift <- 0.12
          } else {
            
            net.cell <- graph_from_data_frame(
              d = edges.rec()[, c(1:9, 12:17)], 
              vertices = nodes.rec[, c(1:13, 18, ncol(nodes.rec))], 
              directed = T
            )
            
            V(net.cell)$node.size <- node.size.max
            
            layout.cell <- layout.pathway()
            
            ymin <- min(layout.cell[, 2]) - 0.1
            ymax <- max(layout.cell[, 2]) + 0.2
            
            label.shift <- 0.2
          }
          
          V(net.cell)$class <- factor(
            V(net.cell)$class, 
            levels = c(
              'class A', 'class B1', 'class B2', 'class C', 'class F', 'orphan', 
              'GPCR', 'Gα[s]', 'Gα[i/o]', 'Gα[q/11]', 'Gα[12/13]',
              'β-arrestin', 'RAMP', 'RGS', 'ligand'
            )
          )
          
          set.seed(1)
          output$plt.cell.paths <- renderPlot({isolate(
            ggraph(net.cell, layout = layout.cell) + 
              geom_node_point(
                aes(filter = (class != 'ligand')), 
                colour = 'white', size = 5
              ) +
              geom_edge_link(
                aes(
                  filter = (
                    node1.name2 %in% expressed & node2.name2 %in% expressed &
                      (is.na(primary) | primary == FALSE)
                  )
                ), 
                width = 1, alpha = 0.5, colour = 'grey70',
                arrow = arrow(length = unit(4, 'mm')), 
                start_cap = circle(2, 'mm'),
                end_cap = circle(2, 'mm')
              ) +
              geom_edge_link(
                aes(filter = (
                  node1.name2 %in% expressed & node2.name2 %in% expressed & 
                    !is.na(primary) & primary == TRUE)
                ), 
                width = 1.2, alpha = 0.5, colour = 'grey30',
                arrow = arrow(length = unit(4, 'mm')), 
                start_cap = circle(2, 'mm'),
                end_cap = circle(2, 'mm')
              ) +
              geom_node_point(
                aes(colour = class, filter = (alt_name %in% expressed), size = node.size)
              ) + 
              geom_node_label(
                aes(label = name, colour = class, filter = (alt_name %in% expressed)), 
                family = typeface, show.legend = FALSE, fill = 'white', alpha = 0.5,
                size = 3, nudge_y = label.shift, 
                label.padding = unit(0.1, 'lines'), label.r = unit(0.1, 'lines')
              ) +
              xlim(min(layout.cell[, 1]), max(layout.cell[, 1]) + 0.15) +
              ylim(ymin, ymax) +
              ggtitle(
                plot.title,
                subtitle = paste0('primary Gα families highlighted in dark grey')
              ) +
              theme_void() +
              theme(
                plot.title = element_text(hjust = 0.5, vjust = 0, size = 15, family = typeface),
                plot.subtitle = element_text(hjust = 0.5, vjust = 0, size = 12, family = typeface),
                legend.text = element_text(size = 15, family = typeface, colour = 'white')
              ) +
              scale_colour_manual(
                values = colour.key[as.character(
                  unique(V(net.cell)$class[V(net.cell)$alt_name %in% expressed])
                )], 
                labels = parse_labels
              ) + 
              guides(
                size = guide_legend(override.aes = list(colour = NA), title = NULL),
                colour = guide_legend(override.aes = list(colour = NA), title = NULL)
              )
          )})
        } else {
          output$plt.cell.paths <- renderPlot({isolate(
            ggplot() + theme_void() +
              ylim(0, 1) +
              xlim(0, 1) +
              annotate(
                'text', x = 0.4, y = 0.8, label = '(None found.)', 
                size = 5, colour = 'grey10', family = typeface
              )
          )})
        }
        
        # show other GPCRs expressed in selected cell
        if (input$begintabId == 'tab.query.pathway') {
          
          if (input$celltabId == 'tab.cell.type') {
            other.recs <- ntpm.cell.type$alt_name[
              ntpm.cell.type$nTPM.mean >= nTPM.cutoff &
                ntpm.cell.type$alt_name %in% rec.all &
                !ntpm.cell.type$alt_name %in% nodes.rec$node_id &
                ntpm.cell.type$tissue_cell_type == tolower(cell.type.full)
            ]
            if (length(other.recs) == 0) {
              other.recs <- '(None found.)'
            }
            output$cell.type.others <- renderUI({isolate(
              HTML(paste(
                '<br><b>Other expressed GPCRs without interaction data:</b>', 
                toString(other.recs), 
                sep = '<br>'
              ))
            )})
            
          } else if (input$celltabId == 'tab.cell.line') {
            other.recs <- ntpm.cell.line$alt_name[
              ntpm.cell.line$nTPM >= nTPM.cutoff &
                ntpm.cell.line$alt_name %in% rec.all &
                !ntpm.cell.line$alt_name %in% nodes.rec$node_id &
                ntpm.cell.line$cell_line == cell.line.name
            ]
            if (length(other.recs) == 0) {
              other.recs <- '(None found.)'
            }
            output$cell.line.others <- renderUI({isolate(
              HTML(paste(
                '<br><b>Other expressed GPCRs without interaction data:</b>', 
                toString(other.recs), 
                sep = '<br>'
              ))
            )})
          } else if (input$celltabId == 'tab.cell.custom') {
            
            if ('value' %in% names(user.context)) {
              user.context <- user.context[user.context$value >= nTPM.cutoff,]
            }
            
            if ('gene' %in% names(user.context)) {
              
              other.recs <- pathway.proteins$alt_name[
                grepl('^0', pathway.proteins$family) &
                  pathway.proteins$hgnc_symbol %in% user.context$gene &
                  !pathway.proteins$hgnc_symbol %in% nodes.rec$hgnc_symbol
              ]
              
            } else if ('uniprot' %in% names(user.context)) {
              
              other.recs <- pathway.proteins$alt_name[
                grepl('^0', pathway.proteins$family) &
                  pathway.proteins$uniprot_gn_id %in% user.context$uniprot &
                  !pathway.proteins$uniprot_gn_id %in% nodes.rec$uniprot_gn_id
              ]
              
            }
            
            if (length(other.recs) == 0) {
              other.recs <- '(None found.)'
            }
            output$user.cell.others <- renderUI({isolate(
              HTML(paste(
                '<br><b>Other expressed GPCRs without interaction data:</b>', 
                toString(other.recs), 
                sep = '<br>'
              ))
            )})
          }
        } else {
          output$cell.type.others <- renderUI({isolate('')})
          output$cell.line.others <- renderUI({isolate('')})
          output$user.cell.others <- renderUI({isolate('')})
        }
      }
    }
  })
  
  ## arrange plots =============================================================
  output$plt.panels <- renderUI({
    
    # idle initially
    req(rv$plotted)
    
    column(
      8,
      if (rv$plotted %in% c(rec.sel, lig.sel)) {
        withSpinner(
          plotOutput('plt.rec.anatogram'), color = '#b3c2cb', type = 1
        )
      } else {
        NULL
      },
      div(
        style = 'position: relative',
        withSpinner(
          plotOutput(
            outputId = 'plt.rec.potential',
            hover = hoverOpts(
              'plt.hover', delay = 100, delayType = 'debounce'
            )
          ),
          color = '#b3c2cb', type = 1, caption = 'Preparing plot...'
        ),
        uiOutput('hover.info')
      ),
      withSpinner(
        plotOutput(outputId = 'plt.cell.paths'), color = '#b3c2cb', type = 1
      )
    )
  })
  
}


# RUN APPLICATION ##############################################################

shinyApp(UI, server)
