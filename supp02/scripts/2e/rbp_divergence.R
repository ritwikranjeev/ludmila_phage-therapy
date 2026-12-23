# Supplementary Figure 2e — the OCPT-Ludmila adsorption apparatus: windowed
# amino-acid identity along the two fibre proteins, against phiP68 and against
# S24-1.
#
# Run with ../../run.sh 2e, which supplies FIG_DATA and FIG_OUT.
#
# This panel extends the VIRIDIC comparison of Supp. Figure 2d from whole-genome
# similarity to per-protein identity, over the same reference set.
#
# WHAT THE PANEL SHOWS
#
# Two tracks per protein, in consecutive 40-residue windows. Both proteins are
# the most divergent of any substantial size in the genome: mean 65.5% (LUD_17)
# and 50.8% (LUD_15) across eight Rosenblumvirus relatives, against 92.4% for
# every other protein longer than 300 aa. The adsorption apparatus is the part
# of this genome that is changing.
#
# Against phiP68, LUD_17 divergence is a single clean step: 82.5-100% across
# residues 1-240, then 37.5-75% from residue 241 on. Against S24-1 the same
# protein holds 95-100% end to end, with no step at all. The two tracks
# together are the point of the panel: the C-terminal region is divergent from
# the structurally characterised phage and conserved among Ludmila's closest
# relatives, so it is a feature of this lineage rather than of this isolate.
#
# WHY TWO REFERENCES
#
# phiP68 is the only member of the genus with a solved virion structure, so the
# RBP assignment has to be anchored there. It is not the nearest neighbour.
# LUD_17 is 68.1% identical to the phiP68 tail fibre and 98.6% identical to the
# S24-1 orthologue. A phiP68 track alone therefore measures distance to the
# structural reference and invites it to be read as divergence per se, which
# the S24-1 track shows it is not.
#
# WHAT LUD_15 IS, AND IS NOT
#
# LUD_15 is not the P68 head fibre. In the P68 structures (Hrebik et al. 2019,
# Sci Adv 5:eaaw7414) the head fibre is a separate, much smaller protein: PDB
# 6IAW, "Structure of head fiber and inner core protein gp22 of native
# bacteriophage P68", models a head fibre of 67 residues. No published P68 head
# fibre is 481 residues long, and no internal domain map for a protein of this
# length can be sourced to the P68 literature. No receptor-binding domain is
# assigned to LUD_15 here, and none is shaded on the panel.
#
# LUD_17 survives the same check. PDB 6IAC, "Portal and tail of native
# bacteriophage P68", carries a 647-residue minor structural protein, and PDB
# 6IAB, "Tail fiber of Staphylococcus aureus phage P68", is 653 residues. A
# 642 aa homologue at 68.1% identity is a tail fibre, so the RBP assignment for
# LUD_17 stands as putative.
#
# LUD_15 is labelled by what can be defended: Pharokka calls it a tail protein,
# and it is 481 aa at 83.2% identity to a phiP68 protein of the same length. No
# functional claim is made for it, and NEITHER track carries shading. The
# dotted line is the divergence breakpoint measured on the phiP68 track only,
# since that is the only track with a step to find. On LUD_15 it lands near
# residue 201 and summarises a decline that is not a single step; read the
# track, not the line.
#
# WHAT THIS PANEL DOES AND DOES NOT LICENCE
#
# It supports WTA-dependent adsorption through a phiP68 gp17-family RBP. It
# does NOT transfer phiP68's glycan specificity to OCPT-Ludmila. phiP68
# requires TarS-mediated beta-1,4-GlcNAc and is blocked by TarM-mediated
# alpha-GlcNAc, but Ludmila's receptor-binding region is only 37-75% identical
# to phiP68's — the diverged hook is the whole point of the panel — so its
# specificity cannot be inherited wholesale. The S24-1 track says where the
# specificity may be read from instead: scripts/2e/rbp_cluster_assignment.py
# places LUD_17 in the phiCSA13 RBP cluster, not the phiP68 cluster.
#
# The host-range panel says the same thing. tarM presence predicts resistance
# for only 52 of 83 isolates (63%): 17 tarM+ isolates are fully susceptible,
# including the propagation host USA300, which carries both tarM and tarS
# (Winstel et al. 2015 mBio 6:e00632-15). tarP is worse: 11 of 14 tarP+
# isolates are fully susceptible. Gene presence is not glycan state — TarM and
# TarS compete for the same C-4 position, and alpha-GlcNAc levels track clonal
# complex rather than tarM presence (Nordhoff et al. 2025 Vet Microbiol).
#
# Ten isolates have tarS without tarM or tarP, the maximally permissive
# genotype, and are still not fully susceptible (BOR-02, -05, -07, -08, -14,
# -23, DTD-23, VISA-04, -05, -14). WTA glycosylation cannot explain those; all
# three VISA isolates among them are fully resistant, consistent with a
# post-adsorption block.
#
# NO STATISTICS ON THIS PANEL
#
# Same rule as fig07/scripts/figure7.R: no p-values. tarM does not survive
# correction here — nominal p = 0.038, p = 0.167 with the VISA isolates removed.
# Those numbers live in fig07/work/gene_grid_stats.tsv with their corrections
# attached, not on the figure.
#
# Inputs, in data/2e (FIG_DATA):
#   rbp_windows.tsv     windowed identity, from scripts/2e/rbp_orthology.py
#   rbp_orthology.tsv   per-CDS identities; used only for the genome-wide
#                       reference lines, and optional
#
# Optional overrides:
#   FIG_DPI          PNG resolution (default 600)
#   FIG_SUBTITLE=1   show the methods subtitle (default off, as in figure7.R)
#   FIG_2E_WIDTH     width in inches (default 7.2)
#   FIG_2E_HEIGHT    height in inches (default 3.8)

if (!interactive()) pdf(NULL)

suppressPackageStartupMessages({
  library(ggplot2)
})

need <- function(v) {
  x <- Sys.getenv(v, unset = NA_character_)
  if (is.na(x)) stop(v, " must be set. Run this figure with ./run.sh")
  x
}
env_or <- function(v, d) { x <- Sys.getenv(v, unset = ""); if (nzchar(x)) x else d }

data_dir    <- need("FIG_DATA")
results_dir <- need("FIG_OUT")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

FIG_DPI      <- as.numeric(env_or("FIG_DPI", "600"))
FIG_SUBTITLE <- env_or("FIG_SUBTITLE", "0") != "0"
FIG_W        <- as.numeric(env_or("FIG_2E_WIDTH", "7.2"))
FIG_H        <- as.numeric(env_or("FIG_2E_HEIGHT", "3.8"))

# ---- constants, matched to figure7.R --------------------------------------

TXT_COL           <- "black"
SIZE_AXIS_X       <- 8
SIZE_AXIS_TITLE   <- 9
SIZE_STRIP        <- 9
SIZE_LEGEND       <- 8
SIZE_ANNOT        <- 5.4
BREAK_COL         <- "gray35"
REF_LINE_COL      <- "gray55"

# GROUP_COLORS["B"] and ["A"] in figure7.R. The structural reference keeps the
# red the breakpoint line used to carry; the breakpoint is now grey, so no two
# elements of the panel share a colour.
TRACK_COLORS <- c("phiP68" = "#8B1E24", "S24-1" = "#2F6F3E")

# Point shapes carry the same distinction as the colours, so the panel still
# reads when printed in greyscale or by a colour-blind reader. Filled square
# and filled triangle: both take colour rather than fill, so one scale drives
# both aesthetics and the legend stays a single row.
TRACK_SHAPES <- c("phiP68" = 15, "S24-1" = 17)

# The reference the breakpoint is measured on. The S24-1 track has no step, so
# running the breakpoint finder over it would return an artefact of the noise.
BREAK_REF <- "phiP68"

base_font <- function() {
  bf <- "Times New Roman"
  if (requireNamespace("systemfonts", quietly = TRUE) &&
      !bf %in% unique(systemfonts::system_fonts()$family)) bf <- "Times"
  bf
}
bf <- base_font()

# ---- inputs ---------------------------------------------------------------

win_path  <- file.path(data_dir, "rbp_windows.tsv")
orth_path <- file.path(data_dir, "rbp_orthology.tsv")
if (!file.exists(win_path)) {
  stop("Missing input: ", win_path,
       "\nRun scripts/2e/rbp_orthology.py first.")
}

win <- utils::read.delim(win_path, stringsAsFactors = FALSE)
req <- c("cds", "label", "protein_length_aa", "reference", "window_start",
         "window_end", "identity_pct")
absent <- setdiff(req, names(win))
if (length(absent)) {
  stop("rbp_windows.tsv is missing column(s): ", paste(absent, collapse = ", "),
       "\nRegenerate it with scripts/2e/rbp_orthology.py.")
}
if (!nrow(win)) stop("rbp_windows.tsv has no rows")

refs <- intersect(names(TRACK_COLORS), unique(win$reference))
if (!length(refs)) {
  stop("rbp_windows.tsv carries no reference this panel has a colour for: ",
       paste(unique(win$reference), collapse = ", "))
}
missing_shape <- setdiff(refs, names(TRACK_SHAPES))
if (length(missing_shape)) {
  stop("No point shape defined for reference(s): ",
       paste(missing_shape, collapse = ", "))
}
win <- win[win$reference %in% refs, , drop = FALSE]
win$reference <- factor(win$reference, levels = refs)
win$x <- (win$window_start + win$window_end) / 2

# Track order: putative RBP on top. Strip headers are fixed here rather than
# taken from the label column of rbp_windows.tsv, so the wording can be
# corrected without regenerating the table. The reference is named in the
# legend, not in the strip, since each protein now carries more than one.
ord <- c("LUD_17", "LUD_15")
ord <- ord[ord %in% win$cds]
if (!length(ord)) stop("Neither LUD_17 nor LUD_15 is present in rbp_windows.tsv")
STRIP_LABELS <- c(
  LUD_17 = "LUD_17 - Putative RBP, 642 aa",
  LUD_15 = "LUD_15 - Tail protein, 481 aa"
)
strip_for <- function(cds) {
  if (!cds %in% names(STRIP_LABELS)) stop("No strip label defined for ", cds)
  STRIP_LABELS[[cds]]
}
win$panel <- factor(vapply(win$cds, strip_for, character(1)),
                    levels = vapply(ord, strip_for, character(1)))

# Genome-wide reference lines: mean identity to each reference across every CDS
# other than the two fibres. Computed, not hardcoded, and skipped if the table
# is absent so the panel still draws from rbp_windows.tsv alone.
ref_lines <- data.frame(reference = character(0), y = numeric(0))
if (file.exists(orth_path)) {
  orth <- utils::read.delim(orth_path, stringsAsFactors = FALSE)
  if (all(c("reference", "cds", "identity_pct") %in% names(orth))) {
    for (r in refs) {
      k <- orth$reference == r & !orth$cds %in% ord &
           !is.na(suppressWarnings(as.numeric(orth$identity_pct)))
      v <- suppressWarnings(as.numeric(orth$identity_pct[k]))
      if (length(v)) {
        ref_lines <- rbind(ref_lines,
                           data.frame(reference = r, y = mean(v),
                                      stringsAsFactors = FALSE))
      }
    }
  }
}
if (nrow(ref_lines)) ref_lines$reference <- factor(ref_lines$reference,
                                                   levels = refs)

# Observed divergence breakpoint: the first window whose identity falls below
# the midpoint between that track's own maximum and minimum. Descriptive, so it
# is recomputed rather than fixed, and measured on BREAK_REF only.
#
# Drawn for both proteins, since neither has a published internal boundary. On
# LUD_15 it returns residue ~201 and summarises a decline that is not a single
# step, so it is a reading aid rather than a claimed domain edge.
breakpoint <- function(d) {
  d <- d[order(d$x), ]
  thr <- (max(d$identity_pct) + min(d$identity_pct)) / 2
  i <- which(d$identity_pct < thr)
  if (!length(i)) return(NA_real_)
  d$window_start[i[1]]
}
brk <- data.frame(cds = character(0), x = numeric(0))
if (BREAK_REF %in% refs) {
  bsrc <- win[win$reference == BREAK_REF, , drop = FALSE]
  brk <- do.call(rbind, lapply(split(bsrc, bsrc$cds), function(d) {
    data.frame(cds = d$cds[1], x = breakpoint(d), stringsAsFactors = FALSE)
  }))
  brk <- brk[brk$cds %in% ord & !is.na(brk$x), , drop = FALSE]
}
if (nrow(brk)) brk$panel <- factor(vapply(brk$cds, strip_for, character(1)),
                                   levels = levels(win$panel))

# ---- panel ----------------------------------------------------------------

p <- ggplot()

if (nrow(ref_lines)) {
  p <- p + geom_hline(data = ref_lines,
                      aes(yintercept = y, colour = reference),
                      linetype = "dashed", linewidth = 0.3, show.legend = FALSE)
}
if (nrow(brk)) {
  p <- p + geom_vline(data = brk, aes(xintercept = x), linetype = "dotted",
                      linewidth = 0.35, colour = BREAK_COL)
}

p <- p +
  geom_step(data = win, aes(x = x, y = identity_pct, colour = reference),
            direction = "mid", linewidth = 0.45) +
  geom_point(data = win, aes(x = x, y = identity_pct, colour = reference,
                             shape = reference), size = 0.9) +
  facet_wrap(~ panel, ncol = 1, scales = "free_x") +
  scale_colour_manual(values = TRACK_COLORS, breaks = refs,
                      name = NULL,
                      labels = paste("identity to", refs)) +
  scale_shape_manual(values = TRACK_SHAPES, breaks = refs,
                     name = NULL,
                     labels = paste("identity to", refs)) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25),
                     expand = expansion(mult = c(0.02, 0.08))) +
  scale_x_continuous(expand = expansion(mult = c(0.01, 0.01))) +
  labs(x = "Residue position",
       y = "Amino-acid identity (%)")

# One annotation per reference line, at the right edge of the FIRST facet only.
# annotate() would repeat it in every facet, where on the lower track it prints
# straight through the data. The lines themselves are still drawn in both.
#
# The genome-wide means can fall within a percentage point of each other, in
# which case two labels would overprint; they are collapsed into one placed at
# their midpoint.
if (nrow(ref_lines)) {
  lab <- if (nrow(ref_lines) > 1L && diff(range(ref_lines$y)) < 8) {
    data.frame(y = mean(ref_lines$y),
               text = sprintf("genome-wide mean, other CDS (%s)",
                              paste(sprintf("%.0f%%", ref_lines$y),
                                    collapse = " / ")),
               stringsAsFactors = FALSE)
  } else {
    data.frame(y = ref_lines$y,
               text = sprintf("genome-wide mean, other CDS (%.0f%%)",
                              ref_lines$y),
               stringsAsFactors = FALSE)
  }
  lab$panel <- factor(levels(win$panel)[1], levels = levels(win$panel))
  p <- p + geom_text(data = lab, aes(x = Inf, y = y, label = text),
                     hjust = 1.05, vjust = -0.5, size = SIZE_ANNOT / .pt,
                     family = bf, colour = REF_LINE_COL, inherit.aes = FALSE)
}
if (FIG_SUBTITLE) {
  p <- p + labs(subtitle = paste0(
    "Identity in ", unique(win$window_end - win$window_start + 1)[1],
    "-residue windows. Dotted: divergence breakpoint on the ", BREAK_REF,
    " track."))
}

p <- p + theme_bw(base_family = bf) +
  theme(
    text               = element_text(family = bf, colour = TXT_COL),
    plot.subtitle      = element_text(size = SIZE_AXIS_X, colour = TXT_COL),
    axis.text          = element_text(size = SIZE_AXIS_X, colour = TXT_COL,
                                      face = "bold"),
    axis.title         = element_text(size = SIZE_AXIS_TITLE, colour = TXT_COL,
                                      face = "bold"),
    strip.text         = element_text(size = SIZE_STRIP, colour = TXT_COL,
                                      face = "bold", hjust = 0),
    strip.background   = element_blank(),
    panel.grid.minor   = element_blank(),
    panel.grid.major.x = element_blank(),
    legend.position    = "top",
    legend.justification = "left",
    legend.margin      = margin(b = -4, unit = "pt"),
    legend.key.height  = unit(10, "pt"),
    legend.text        = element_text(size = SIZE_LEGEND, colour = TXT_COL,
                                      face = "bold")
  )

out <- file.path(results_dir, "rbp_divergence.png")
ggsave(out, p, width = FIG_W, height = FIG_H, dpi = FIG_DPI, bg = "white")
cat("wrote", out, "\n")

src <- file.path(results_dir, "rbp_divergence_source_data.tsv")
utils::write.table(win[, c("cds", "label", "protein_length_aa", "ref_length_aa",
                           "reference", "window_start", "window_end",
                           "identity_pct")],
                   src, sep = "\t", quote = FALSE, row.names = FALSE)
cat("wrote", src, "\n")
