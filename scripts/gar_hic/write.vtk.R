#' write.vtk
#'
#' Convert the FLAMINGO predicted 3D genome structure into .vtk format for visualization
#' @param points 3D coordiantes predicted by FLAMINGO in x,y,z format.
#' @param lookup_table The annotation for each point, could be labels or scores, i.e. TAD annotations.
#' @param name output file name
#' @param opt_path output file path
#' @keywords FLAMINGO
#' @return Write out a .vtk file for visualization using Paraview
#' @export
write.vtk <- function(points,lookup_table,name,opt_path){
  write.table("# vtk DataFile Version 1.0",opt_path,col.names = F,row.names = F,sep = "\n",quote=F)
  # cat("# vtk DataFile Version 1.0\n")
  write.table(name,opt_path,col.names = F,row.names = F,sep = "\n",quote=F,append = T)
  write.table("ASCII",opt_path,col.names = F,row.names = F,sep = "\n",quote=F,append = T)
  write.table("\nDATASET POLYDATA",opt_path,col.names = F,row.names = F,sep = "\n",quote=F,append = T)
  n_points <- dim(points)[1]
  write.table(paste("POINTS",n_points,"float"),opt_path,col.names = F,row.names = F,sep = "\n",quote=F,append = T)
  write.table(points,opt_path,col.names = F,row.names = F,quote=F,append = T)
  write.table("\n",opt_path,col.names = F,row.names = F,sep = "\n",quote=F,append = T)
  write.table(paste("LINES 1",n_points+1,n_points),opt_path,col.names = F,row.names = F,sep = "\n",quote=F,append = T)
  lines <- 0:(n_points-1)
  write.table(lines,opt_path,col.names = F,row.names = F,sep = "\n",quote=F,append = T)
  write.table("\n",opt_path,col.names = F,row.names = F,sep = "\n",quote=F,append = T)
  write.table(paste("POINT_DATA",n_points),opt_path,col.names = F,row.names = F,sep = "\n",quote=F,append = T)
  write.table(paste("SCALARS volume float\n","LOOKUP_TABLE default"),opt_path,col.names = F,row.names = F,sep = "\n",quote=F,append = T)
  write.table(lookup_table,opt_path,col.names = F,row.names = F,sep = "\n",quote=F,append = T)
}


#' Read a BED file into a data.frame
#'
#' @param bed_path Path to a BED file with at least 3 columns.
#' @return A data.frame with standardized `chrom`, `start`, and `end` columns.
read.bed.intervals <- function(bed_path) {
  bed <- read.delim(
    bed_path,
    header = FALSE,
    sep = "\t",
    stringsAsFactors = FALSE,
    comment.char = "",
    quote = ""
  )

  if (ncol(bed) < 3) {
    stop("BED file must contain at least 3 columns: chrom, start, end.")
  }

  colnames(bed)[1:3] <- c("chrom", "start", "end")
  bed$chrom <- as.character(bed$chrom)
  bed$start <- as.integer(bed$start)
  bed$end <- as.integer(bed$end)

  if (any(is.na(bed$start)) || any(is.na(bed$end))) {
    stop("BED start/end columns must be numeric.")
  }

  bed
}


#' Read FLAMINGO 5 kb windows with 3D coordinates
#'
#' @param txt_path Path to a FLAMINGO result txt file with columns:
#'   chrom, start, end, x, y, z.
#' @return A data.frame with genomic window columns and point coordinates.
read.flamingo.windows <- function(txt_path) {
  windows <- read.delim(
    txt_path,
    header = FALSE,
    sep = "\t",
    stringsAsFactors = FALSE
  )

  if (ncol(windows) < 6) {
    stop("FLAMINGO txt must contain at least 6 columns: chrom, start, end, x, y, z.")
  }

  colnames(windows)[1:6] <- c("chrom", "start", "end", "x", "y", "z")
  windows$chrom <- as.character(windows$chrom)
  windows$start <- as.integer(windows$start)
  windows$end <- as.integer(windows$end)
  windows$x <- as.numeric(windows$x)
  windows$y <- as.numeric(windows$y)
  windows$z <- as.numeric(windows$z)

  if (any(is.na(windows$start)) || any(is.na(windows$end))) {
    stop("FLAMINGO window start/end columns must be numeric.")
  }

  if (any(is.na(windows$x)) || any(is.na(windows$y)) || any(is.na(windows$z))) {
    stop("FLAMINGO x/y/z columns must be numeric.")
  }

  windows
}


#' Count BED peaks overlapping each FLAMINGO window
#'
#' @param windows FLAMINGO windows returned by `read.flamingo.windows()`.
#' @param bed BED intervals returned by `read.bed.intervals()`.
#' @return The `windows` data.frame with `peak_count` added.
count.peaks.per.window <- function(windows, bed) {
  if (nrow(windows) == 0) {
    stop("No windows found in FLAMINGO txt.")
  }

  if (nrow(bed) == 0) {
    windows$peak_count <- integer(nrow(windows))
    return(windows)
  }

  peak_count <- integer(nrow(windows))

  bed_by_chrom <- split(seq_len(nrow(bed)), bed$chrom)

  for (i in seq_len(nrow(windows))) {
    chr_idx <- bed_by_chrom[[windows$chrom[i]]]

    if (is.null(chr_idx)) {
      next
    }

    peak_count[i] <- sum(
      bed$end[chr_idx] > windows$start[i] &
        bed$start[chr_idx] < windows$end[i]
    )
  }

  windows$peak_count <- peak_count
  windows
}


#' Build a lookup table from a BED file by counting peaks per 5 kb FLAMINGO window
#'
#' @param txt_path Path to the FLAMINGO result txt file.
#' @param bed_path Path to a BED file containing peak intervals.
#' @return A list with `points`, `lookup_table`, and `window_table`.
build.vtk.lookup.from.bed <- function(txt_path, bed_path) {
  windows <- read.flamingo.windows(txt_path)
  bed <- read.bed.intervals(bed_path)
  annotated_windows <- count.peaks.per.window(windows = windows, bed = bed)

  list(
    points = annotated_windows[, c("x", "y", "z")],
    lookup_table = annotated_windows$peak_count,
    window_table = annotated_windows
  )
}


#' Write a VTK file using peak counts per FLAMINGO window
#'
#' Each row in the FLAMINGO txt is treated as one 5 kb genomic window with one 3D point.
#' For each window, the lookup value is the number of BED peaks overlapping that window.
#'
#' @param txt_path Path to the FLAMINGO result txt file with columns:
#'   chrom, start, end, x, y, z.
#' @param bed_path Path to a BED file containing peak intervals.
#' @param name Output file label stored in the VTK header.
#' @param opt_path Output VTK path.
#' @param annotation_prefix Optional prefix for writing a window annotation TSV.
#' @return Invisibly returns the annotation list used to build the lookup table.
#' @export
write.vtk.from.bed <- function(
  txt_path,
  bed_path,
  name,
  opt_path,
  annotation_prefix = NULL
) {
  annotations <- build.vtk.lookup.from.bed(
    txt_path = txt_path,
    bed_path = bed_path
  )

  write.vtk(
    points = annotations$points,
    lookup_table = annotations$lookup_table,
    name = name,
    opt_path = opt_path
  )

  if (!is.null(annotation_prefix)) {
    write.table(
      annotations$window_table,
      paste0(annotation_prefix, ".window_peak_counts.tsv"),
      sep = "\t",
      quote = FALSE,
      row.names = FALSE
    )
  }

  invisible(annotations)
}
