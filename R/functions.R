# Copyright 2026 Shanlin Rao
# SPDX-License-Identifier: Apache-2.0

# Custom functions for GPCRchitect Shiny app


# generate coordinate grid centred around (xc, yc) =============================

# arguments:
#  N        number of points to generate
#  xc, yc   centre coordinates
#  int.x    spacing between columns
#  int.y    spacing between rows
#  max.col  maximum number of grid columns

gen_grid <- function(N, xc = 0, yc = 0, int.x = 0.5, int.y = 0.5, max.col = 10) {
  
  # determine column and row numbers
  n.col <- min(N, max.col)
  n.row <- ceiling(N / n.col)
  
  # coordinates beginning from top left
  x.values <- xc + seq(-(n.col - 1) / 2, (n.col - 1) / 2) * int.x
  y.values <- yc + seq((n.row - 1) / 2, -(n.row - 1) / 2) * int.y
  
  # generate matrix of coordinates
  xy.coords <- expand.grid(x = x.values, y = y.values)
  xy.matrix <- as.matrix(xy.coords[seq_len(N), ])
  
  # centre-align nodes in final row
  n.last <- N %% n.col
  if (n.last > 0) {
    idx <- (N - n.last + 1):N
    xy.matrix[idx, 1] <- xy.matrix[idx, 1] - mean(xy.matrix[idx, 1]) + xc
  }
  
  return(xy.matrix)
}


# custom layout for GPCR network ===============================================

# for nodes pre-ordered by interactor: GPCR, Gα, arrestin/GRK, ligand, RAMP, RGS

GPCR_network_layout <- function(
    nodes.df,              
    rec.col.max = NULL,    # maximum number of GPCR columns
    rgs.col.max = NULL,    # maximum number of RGS columns
    lig.expand = NULL,     # expansion factor for width of ligand columns
    margin.y = NULL,       # vertical margin between interacting groups
    margin.ramp = NULL,    # horizontal margin between GPCR and RAMP nodes
    margin.arr = NULL,     # horizontal margin between Gα and arrestin nodes
    margin.fam = NULL,     # horizontal margin between Gα families
    small.network = FALSE  # individual receptor- or ligand-centric plot
) {
  
  # assign defaults depending on mode
  if (small.network) {
    if (is.null(rec.col.max))   rec.col.max   <- 10
    if (is.null(rgs.col.max))   rgs.col.max   <- 10
    if (is.null(lig.expand))    lig.expand    <- 1
    if (is.null(margin.y))      margin.y      <- 1
    if (is.null(margin.ramp))   margin.ramp   <- 1
    if (is.null(margin.arr))    margin.arr    <- 1
    if (is.null(margin.fam))    margin.fam    <- 0.5
  } else {
    if (is.null(rec.col.max))   rec.col.max   <- 20
    if (is.null(rgs.col.max))   rgs.col.max   <- 20
    if (is.null(lig.expand))    lig.expand    <- 1.1
    if (is.null(margin.y))      margin.y      <- 1
    if (is.null(margin.ramp))   margin.ramp   <- 1
    if (is.null(margin.arr))    margin.arr    <- 1
    if (is.null(margin.fam))    margin.fam    <- 1
  }
  
  groups <- unique(nodes.df$interactor)
  
  rec.num <- nrow(nodes.df[nodes.df$interactor == 'GPCR',])
  rec.col <- max(floor(sqrt(rec.num)), rec.col.max)
  
  coord.rec <- gen_grid(rec.num, xc = 0, yc = 0, max.col = rec.col)
  coordinates <- coord.rec
  
  transducers <- unique(nodes.df$class[
    nodes.df$interactor %in% c('Gα', 'arrestin/GRK', 'β-arrestin')])
  
  if (length(transducers) > 0) {
    
    # add margin between families and between Gα and arrestin
    x.values <- c()
    xi <- 0
    for (k in seq_along(transducers)) {
      
      if (k > 1) {
        if (transducers[k] %in% c('arrestin/GRK', 'β-arrestin')) {
          xi <- max(x.values) + margin.arr
        } else {
          xi <- max(x.values) + margin.fam
        }
      }
      
      subtype.num <- nrow(nodes.df[nodes.df$class == transducers[k],])
      x.values <- c(x.values, seq(xi, xi + (subtype.num - 1) * 0.5, 0.5))
    }
    
    # generate centred transducer x-coordinates
    coord.ga.arr <- cbind(
      x.values - median(x.values), rep(min(coord.rec[, 2]) - margin.y, length(x.values))
    )
    coordinates <- rbind(coordinates, coord.ga.arr)
  }
  
  if ('ligand' %in% groups) {
    
    coord.lig <- gen_grid(
      nrow(nodes.df[nodes.df$interactor == 'ligand',]), 
      max.col = rec.col * lig.expand
    )
    coord.lig[, 2] <- coord.lig[, 2] - (
      min(coord.lig[, 2]) - max(coord.rec[, 2]) - margin.y)
    
    coordinates <- rbind(coordinates, coord.lig)
  }
  
  if ('RAMP' %in% groups) {
    
    if (small.network) {
      xc.ramp <- min(min(coordinates[, 1]), (min(coord.rec[, 1]) - margin.ramp))
    } else {
      xc.ramp <- min(coord.rec[, 1]) - margin.ramp
    }
    
    coord.ramp <- gen_grid(
      nrow(nodes.df[nodes.df$interactor == 'RAMP',]), 
      xc = xc.ramp, max.col = 1, int.y = 0.5
    )
    coordinates <- rbind(coordinates, coord.ramp)
  }
  
  if ('RGS' %in% groups) {
    # centred around mean of i/o and q/11 x-coordinates
    ga.reg.indices <- grep('i/o|q/11', nodes.df$class[
      nodes.df$interactor %in% c('Gα', 'arrestin/GRK', 'β-arrestin')])
    
    coord.rgs <- gen_grid(
      nrow(nodes.df[nodes.df$interactor == 'RGS',]), 
      max.col = rgs.col.max,
      xc = median(coord.ga.arr[min(ga.reg.indices):max(ga.reg.indices), 1]), 
      yc = min(coord.ga.arr[, 2]) - margin.y
    )
    coordinates <- rbind(coordinates, coord.rgs)
  }
  
  return(coordinates)
}


# format plot axis breaks and labels ===========================================

integer_breaks <- function(n = 5, ...) {
  f <- function(x) {
    breaks <- floor(pretty(x, n, ...))
    names(breaks) <- attr(breaks, 'labels')
    breaks
  }
  return(f)
}

parse_labels <- function(x) {
  x[grepl('\\[', x)] <- parse(text = x[grepl('\\[', x)])
  x
}
