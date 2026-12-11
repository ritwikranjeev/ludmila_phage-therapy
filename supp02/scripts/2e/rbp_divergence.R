# Supplementary Figure 2e — the OCPT-Ludmila adsorption apparatus: windowed
# amino-acid identity along the two fibre proteins against phiP68.
#
# Run with ../../run.sh 2e, which supplies FIG_DATA and FIG_OUT.
#
# This panel extends the VIRIDIC comparison of Supp. Figure 2d from whole-genome
# similarity to per-protein identity, over the same reference set.
#
# WHAT THE PANEL SHOWS
#
# Two tracks of percent identity to the phiP68 orthologue in consecutive
# 40-residue windows. Both are the most divergent proteins of any substantial
# size in the genome: mean 65.5% (LUD_17) and 50.8% (LUD_15) across eight
# Rosenblumvirus relatives, against 92.4% for every other protein longer than
# 300 aa. The adsorption apparatus is the part of this genome that is changing.
#
# For LUD_17 the divergence is a single clean step: 82.5-100% across residues
# 1-240, then 37.5-75% from residue 241 on. For LUD_15 it is not a single step —
# identity dips across 201-320, recovers to 92% at 321-360, then falls to its
# sustained minimum across 361-480. A protein similar to its orthologue by
# coincidence would diverge evenly along its length; neither of these does.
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
# LUD_15 is labelled by what can be defended: Pharokka calls it a tail
# protein, and it is 481 aa at 83.2% identity to a phiP68 protein of the same
# length. No functional claim is made for it, and NEITHER track carries shading.
# Both carry a dotted line at the divergence breakpoint measured here. On LUD_15
# that line lands near residue 201 and is a coarse summary of a decline that is
# not a single step; read the track, not the line.
#
# WHAT THIS PANEL DOES AND DOES NOT LICENCE
#
# It supports WTA-dependent adsorption through a phiP68 gp17-family RBP. It
# does NOT transfer phiP68's glycan specificity to OCPT-Ludmila. phiP68
# requires TarS-mediated beta-1,4-GlcNAc and is blocked by TarM-mediated
# alpha-GlcNAc, but Ludmila's receptor-binding region is only 37-75% identical
# to phiP68's — the diverged hook is the whole point of the panel — so its
# specificity cannot be inherited wholesale.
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
#                       reference line, and optional
#
# Optional overrides:
#   FIG_DPI          PNG resolution (default 600)
#   FIG_SUBTITLE=1   show the methods subtitle (default off, as in figure7.R)
#   FIG_2E_WIDTH     width in inches (default 7.2)
#   FIG_2E_HEIGHT    height in inches (default 3.4)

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
FIG_H        <- as.numeric(env_or("FIG_2E_HEIGHT", "3.4"))

# ---- constants, matched to figure7.R --------------------------------------

TXT_COL           <- "black"
SIZE_AXIS_X       <- 8
SIZE_AXIS_TITLE   <- 9
SIZE_STRIP        <- 9
SIZE_ANNOT        <- 5.4
LINE_COL          <- "gray15"
BREAK_COL         <- "#8B1E24"   # GROUP_COLORS["B"] in figure7.R
REF_LINE_COL      <- "gray55"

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
       "\nRun scripts/rbp_orthology.py first (./run.sh analysis).")
}

win <- utils::read.delim(win_path, stringsAsFactors = FALSE)
req <- c("cds", "label", "protein_length_aa", "window_start", "window_end",
         "identity_pct")
absent <- setdiff(req, names(win))
if (length(absent)) {
  stop("rbp_windows.tsv is missing column(s): ", paste(absent, collapse = ", "),
       "\nRegenerate it with scripts/rbp_orthology.py.")
}
if (!nrow(win)) stop("rbp_windows.tsv has no rows")

win$x <- (win$window_start + win$window_end) / 2

# Track order: putative RBP on top. Strip headers are fixed here rather than
# taken from the label column of rbp_windows.tsv, so the wording can be
# corrected without regenerating the table.
ord <- c("LUD_17", "LUD_15")
ord <- ord[ord %in% win$cds]
if (!length(ord)) stop("Neither LUD_17 nor LUD_15 is present in rbp_windows.tsv")
STRIP_LABELS <- c(
  LUD_17 = "LUD_17 - Putative RBP compared to phiP68 tail fibre",
  LUD_15 = "LUD_15 - Tail protein compared to its phiP68 homologue"
)
strip_for <- function(cds) {
  if (!cds %in% names(STRIP_LABELS)) stop("No strip label defined for ", cds)
  STRIP_LABELS[[cds]]
}
win$panel <- factor(vapply(win$cds, strip_for, character(1)),
                    levels = vapply(ord, strip_for, character(1)))

# Genome-wide reference line: mean identity to phiP68 across every CDS other
# than the two fibres. Computed, not hardcoded, and skipped if the table is
# absent so the panel still draws from rbp_windows.tsv alone.
ref_line <- NA_real_
if (file.exists(orth_path)) {
  orth <- utils::read.delim(orth_path, stringsAsFactors = FALSE)
  if (all(c("reference", "cds", "identity_pct") %in% names(orth))) {
    k <- orth$reference == "phiP68" & !orth$cds %in% ord &
         !is.na(suppressWarnings(as.numeric(orth$identity_pct)))
    v <- suppressWarnings(as.numeric(orth$identity_pct[k]))
    if (length(v)) ref_line <- mean(v)
  }
}

# Observed divergence breakpoint: the first window whose identity falls below
# the midpoint between that track's own maximum and minimum. Descriptive, so it
# is recomputed rather than fixed.
#
# Drawn for both tracks, since neither has a published internal boundary. On
# LUD_15 it returns residue ~201 and summarises a decline that is not a single
# step, so it is a reading aid rather than a claimed domain edge.
breakpoint <- function(d) {
  d <- d[order(d$x), ]
  thr <- (max(d$identity_pct) + min(d$identity_pct)) / 2
  i <- which(d$identity_pct < thr)
  if (!length(i)) return(NA_real_)
  d$window_start[i[1]]
}
brk <- do.call(rbind, lapply(split(win, win$cds), function(d) {
  data.frame(cds = d$cds[1], x = breakpoint(d), stringsAsFactors = FALSE)
}))
brk <- brk[brk$cds %in% ord & !is.na(brk$x), , drop = FALSE]
if (nrow(brk)) brk$panel <- factor(vapply(brk$cds, strip_for, character(1)),
                                   levels = levels(win$panel))

# ---- panel ----------------------------------------------------------------

p <- ggplot()

if (is.finite(ref_line)) {
  p <- p + geom_hline(yintercept = ref_line, linetype = "dashed",
                      linewidth = 0.3, colour = REF_LINE_COL)
}
if (nrow(brk)) {
  p <- p + geom_vline(data = brk, aes(xintercept = x), linetype = "dotted",
                      linewidth = 0.35, colour = BREAK_COL)
}

p <- p +
  geom_step(data = win, aes(x = x, y = identity_pct), direction = "mid",
            linewidth = 0.45, colour = LINE_COL) +
  geom_point(data = win, aes(x = x, y = identity_pct), size = 0.6,
             colour = LINE_COL) +
  facet_wrap(~ panel, ncol = 1, scales = "free_x") +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25),
                     expand = expansion(mult = c(0.02, 0.08))) +
  scale_x_continuous(expand = expansion(mult = c(0.01, 0.01))) +
  labs(x = "Residue position",
       y = "Amino-acid identity (%)")

if (is.finite(ref_line)) {
  p <- p + annotate("text", x = Inf, y = ref_line, hjust = 1.05, vjust = -0.5,
                    size = SIZE_ANNOT / .pt * 1.0, family = bf,
                    colour = REF_LINE_COL,
                    label = sprintf("genome-wide mean, other CDS (%.0f%%)",
                                    ref_line))
}
if (FIG_SUBTITLE) {
  p <- p + labs(subtitle = paste0(
    "Identity in ", unique(win$window_end - win$window_start + 1)[1],
    "-residue windows. Dotted: observed divergence breakpoint."))
}

p <- p + theme_bw(base_family = bf) +
  theme(
    text             = element_text(family = bf, colour = TXT_COL),
    plot.subtitle    = element_text(size = SIZE_AXIS_X, colour = TXT_COL),
    axis.text        = element_text(size = SIZE_AXIS_X, colour = TXT_COL,
                                    face = "bold"),
    axis.title       = element_text(size = SIZE_AXIS_TITLE, colour = TXT_COL,
                                    face = "bold"),
    strip.text       = element_text(size = SIZE_STRIP, colour = TXT_COL,
                                    face = "bold", hjust = 0),
    strip.background = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    legend.position  = "none"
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
