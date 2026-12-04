#!/usr/bin/env Rscript

# script: lendist.R
# Aim: plot contig cumulative length for one or several fasta assemblies
# input can be archived fasta files
# requires bioawk (https://github.com/lh3/bioawk) for rapid feature extraction
#
# Stéphane Plaisance - VIB-Nucleomics Core - 2017-05-11 v1.0
# Stéphane Plaisance - VIB Nucleomics Core - 2026-12-04 v1.1: no shell loop, quoted file names, tempfile (#4)
# Stéphane Plaisance - VIB Nucleomics Core - 2026-12-04 v1.2: system2() runs the literal command "bioawk" (#5)
#
# visit our Git: https://github.com/Nucleomics-VIB

# depends on
library("readr")
library("ggplot2")

# adapt the path to your bioawk executable (or set the BIOAWK variable)
# The file must be named bioawk: its folder goes first in PATH, and system2()
# runs the literal command "bioawk" (#5).
bioawk <- Sys.getenv("BIOAWK", "/opt/biotools/bioawk/bioawk")
if (basename(bioawk) != "bioawk") {
  stop(paste0("BIOAWK must be the path of a file named bioawk: ", bioawk, "\n"), call.=FALSE)
}
Sys.setenv(PATH = paste(dirname(bioawk), Sys.getenv("PATH"), sep = .Platform$path.sep))

# provided arguments
args <- commandArgs(trailingOnly=TRUE)
if (length(args)==0) {
  stop("At least one fasta must be supplied\n", call.=FALSE)
}

# allow blobbing several fasta files: a quoted glob is expanded here
files <- unlist(lapply(args, function(a) {
  if (file.exists(a)) return(a)
  hits <- Sys.glob(a)
  if (length(hits)==0) stop(paste0("file not found: ", a, "\n"), call.=FALSE)
  hits
}))

# collect the lengths in a private temporary file
len.file <- tempfile(pattern = "len_info_", fileext = ".txt")
invisible(file.create(len.file))

cat("# collecting lengths from file(s)\n")

# run bioawk once for each file; each argument is quoted: no shell code (#4)
for (i in seq_along(files)) {
  f <- files[i]
  # the command is a literal; quote each argument here
  res <- system2("bioawk",
                 args = c("-c", "fastx",
                          "-v", shQuote(paste0("id=", i)),
                          "-v", shQuote(paste0("asm=", basename(f))),
                          shQuote("{print id, asm, $name, length($seq)}"),
                          shQuote(f)),
                 stdout = TRUE)
  status <- attr(res, "status")
  if (!is.null(status) && status != 0) {
    stop(paste0("bioawk failed on ", f, "\n"), call.=FALSE)
  }
  cat(paste0(res, "\n"), file = len.file, sep = "", append = TRUE)
}

cat("# loading results and plotting\n")

data <- read_delim(len.file,
                   "\t",
                   escape_double = FALSE,
                   col_names = FALSE,
                   trim_ws = TRUE,
                   col_types = cols())

unlink(len.file)

colnames(data) <- c("idx", "asm", "source","length")
data <- data[order(data$idx,data$length),]
# convert to Mb
data$length <- data$length/1000000

# add columns for plotting
data$cumulative.length <- unlist(tapply(data$length, data$idx, cumsum))
data$contig.index <- ave(data$idx, data$idx, FUN = seq_along)

plots <- pdf(file = "assembly_sizes.pdf", width=5, height=4, onefile = TRUE)

# display y-scale as integer
options(scipen=1000000)

# basis-plot
p1 <- ggplot(data=data, aes(x=contig.index, y=cumulative.length, group=asm)) +
  geom_point(aes(shape=asm), size=1, col="gray50") +
  scale_shape_manual(values = 0:length(unique(data$asm))) +
  theme(axis.text.x = element_text(colour="grey20",size=8,angle=0,hjust=.5,vjust=.5,face="plain"),
        axis.text.y = element_text(colour="grey20",size=8,angle=0,hjust=1,vjust=0,face="plain"),
        axis.title.x = element_text(colour="grey20",size=10,angle=0,hjust=.5,vjust=0,face="plain"),
        axis.title.y = element_text(colour="grey20",size=10,angle=90,hjust=.5,vjust=.5,face="plain"),
        #legend.justification = c(0,1),
        #legend.position = c(0,1),
        legend.title=element_blank(),
        legend.text=element_text(size=5),
        legend.key = element_rect(colour = NA, fill = NA),
        legend.key.size = unit(0.8, 'lines'),
        legend.background = element_rect(fill="transparent"),
        plot.title = element_text(margin=margin(b=0), size = 14))

# plot linear-scale
p1 +
  labs(title="Cumulative length plot\n", x="contig index", y="cumulative size (Mb)")

# plot log-scale
p1 +
  labs(title="Cumulative length plot (log-scale)\n", x="contig index (log10)", y="cumulative size (Mb)") +
  scale_x_log10()

# add boxplot with contig size distribution
data$loglength=log(data$length*1000,10)
formatBack <- function(x) 10^x
p2 <- ggplot(data=data, aes(asm, loglength), size=0.5)
p2 + geom_boxplot() + 
	scale_y_continuous(labels=formatBack) + 
	coord_flip() +
	labs(title="Contig size distribution", y="contig / chr size (kbps)", x="") + 
	theme(axis.text=element_text(size=8), axis.title=element_text(size=10,face="bold"))

close.plots <- dev.off()

cat("# results were plotted to assembly_sizes.pdf\n")
