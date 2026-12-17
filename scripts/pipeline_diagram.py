"""Draw ``docs/by_chromosome/pipeline_diagram.png``: the flow of the pipeline from the alignments to U_obs.

    python scripts/pipeline_diagram.py [output.png]

Run it in ``Udenv`` (it needs matplotlib only). Every sentence of the diagram is in :func:`draw`;
change it there when the pipeline changes, and the boxes take the height their text needs.
Positions are in drawing units, 1652 across, with y growing downwards.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.patches import FancyBboxPatch
from matplotlib.textpath import TextPath

STATUS = "status of 2026-12-17"

WIDTH = 1652.0
FIGURE_WIDTH_INCHES = 13.2
DPI = 200
POINTS_PER_UNIT = FIGURE_WIDTH_INCHES * 72 / WIDTH

INK = "#222222"
GREY = "#555555"
GOLD = "#b5790f"
# face, edge, line style
STYLES = {
    "eti": ("#dce9f5", "#0f6fb0", "-"),
    "ud": ("#fbe9c9", "#b5790f", "-"),
    "notebook": ("#d9eee3", "#159a6c", "-"),
    "files": ("#f0f0f0", "#777777", "-"),
    "result": ("#fadbcd", "#d2601a", "-"),
    "aside": ("#f3e1ec", "#b04e8f", "--"),
}
LEGEND = [
    ("eti", "eti (ensembl_tui) download job"),
    ("ud", "ud command (estimating_ud package)"),
    ("notebook", "Jupyter notebook (plots only)"),
    ("files", "files on disk"),
    ("result", "final result"),
    ("aside", "not part of $U_{obs}$"),
]
# name: (size in points, weight, colour, line height in units)
FONTS = {
    "title": (10.0, "bold", INK, 25.0),
    "body": (8.5, "normal", INK, 20.5),
    "path": (7.3, "normal", GREY, 17.5),
    "head": (10.5, "bold", INK, 26.0),
    "subhead": (9.0, "normal", INK, 22.0),
}
PAD_X = 16.0
PAD_TOP = 13.0
PAD_BOTTOM = 13.0
BLOCK_GAP = 7.0
ARROW_GAP = 50.0
PANEL_PAD = 19.0


def text_width(text: str, font: str) -> float:
    """Width of one line of text in drawing units."""
    if not text.strip():
        return 0.0
    size, weight, _, _ = FONTS[font]
    path = TextPath((0, 0), text, size=size, prop=FontProperties(weight=weight))
    # the drawn text comes out a little wider than its outline, so leave a margin
    return 1.06 * path.get_extents().width / POINTS_PER_UNIT


def split_long_word(word: str, font: str, width: float) -> list[str]:
    """Cut a word wider than the line after a ``/``, ``_`` or ``-``, so that a path or a command can wrap."""
    pieces = []
    while text_width(word, font) > width:
        cuts = [i + 1 for i, char in enumerate(word[:-1]) if char in "/_-"]
        fitting = [i for i in cuts if text_width(word[:i], font) <= width]
        if not fitting:
            break
        pieces.append(word[: fitting[-1]])
        word = word[fitting[-1] :]
    return [*pieces, word]


def wrap(text: str, font: str, width: float) -> list[str]:
    """Greedy word wrap by measured width. A word holds no space, mathtext included."""
    words = [piece for word in text.split() for piece in split_long_word(word, font, width)]
    lines, line = [], ""
    for word in words:
        longer = f"{line} {word}" if line else word
        if line and text_width(longer, font) > width:
            lines.append(line)
            line = word
        else:
            line = longer
    return [*lines, line] if line else lines


def box_lines(width: float, title: str, body: list[str], path: list[str]) -> tuple[list[tuple[float, str, str]], float]:
    """The lines of a box as (offset of the line's top, text, font), and the height of the box.

    A paragraph that starts with ``=`` is one line that is not wrapped (a formula).
    """
    inner = width - 2 * PAD_X
    lines, y = [], PAD_TOP
    for font, paragraphs in (("title", [title] if title else []), ("body", body), ("path", path)):
        if not paragraphs:
            continue
        if lines:
            y += BLOCK_GAP
        for number, paragraph in enumerate(paragraphs):
            if number:
                y += BLOCK_GAP / 2
            wrapped = [paragraph[1:]] if paragraph.startswith("=") else wrap(paragraph, font, inner)
            for line in wrapped:
                lines.append((y, line, font))
                y += FONTS[font][3]
    return lines, y + PAD_BOTTOM


class Diagram:
    """Collects what to draw, so that the height of the figure is known before it is made."""

    def __init__(self) -> None:
        self.operations = []

    def text(self, x: float, top: float, text: str, font: str, align: str = "left", colour: str | None = None) -> None:
        size, weight, font_colour, _ = FONTS[font]
        baseline = top + 0.8 * size / POINTS_PER_UNIT
        self.operations.append(
            lambda ax: ax.text(x, baseline, text, fontsize=size, fontweight=weight, color=colour or font_colour,
                               ha=align, va="baseline")
        )

    def rectangle(self, x: float, top: float, width: float, height: float, face: str, edge: str, style: str = "-",
                  line_width: float = 1.3, rounding: float = 9.0, zorder: float = 2) -> None:
        self.operations.append(
            lambda ax: ax.add_patch(
                FancyBboxPatch((x, top), width, height, boxstyle=f"round,pad=0,rounding_size={rounding}",
                               facecolor=face, edgecolor=edge, linestyle=style, linewidth=line_width, zorder=zorder)
            )
        )

    def box(self, kind: str, x: float, top: float, width: float, title: str, body: list[str] | None = None,
            path: list[str] | None = None, height: float | None = None) -> "Box":
        lines, needed = box_lines(width, title, body or [], path or [])
        height = max(needed, height or 0.0)
        face, edge, style = STYLES[kind]
        self.rectangle(x, top, width, height, face, edge, style)
        for offset, line, font in lines:
            self.text(x + PAD_X, top + offset, line, font)
        return Box(x, top, width, height)

    def panel(self, x: float, top: float, width: float, bottom: float) -> None:
        self.rectangle(x, top, width, bottom - top, "#f9f9f9", "#cccccc", line_width=1.0, rounding=12.0, zorder=1)

    def panel_head(self, x: float, top: float, width: float, title: str, subtitle: str = "") -> float:
        """Write the heading of a panel and return the y below it."""
        y = top + 14.0
        self.text(x + 16.0, y, title, "head")
        if subtitle:
            after_title = x + 16.0 + text_width(title, "head") + 22.0
            if after_title + text_width(subtitle, "subhead") <= x + width - 16.0:
                self.text(after_title, y + 2.5, subtitle, "subhead")
            else:
                y += FONTS["head"][3]
                self.text(x + 16.0, y, subtitle, "subhead")
        return y + FONTS["head"][3] + 10.0

    def arrow(self, points: list[tuple[float, float]], colour: str = INK, style: str = "-", head: bool = True) -> None:
        """A line through the points, with an arrow head at the last one."""

        def draw(ax) -> None:
            xs, ys = zip(*points)
            if len(points) > 2 or not head:
                last = len(points) if not head else len(points) - 1
                ax.plot(xs[:last], ys[:last], color=colour, linestyle=style, linewidth=1.3, zorder=3,
                        solid_capstyle="butt", solid_joinstyle="miter")
            if head:
                ax.annotate("", xy=points[-1], xytext=points[-2], zorder=3,
                            arrowprops={"arrowstyle": "-|>", "color": colour, "linestyle": style, "linewidth": 1.3,
                                        "shrinkA": 0, "shrinkB": 0, "mutation_scale": 11})

        self.operations.append(draw)

    def save(self, height: float, out: Path) -> None:
        fig = plt.figure(figsize=(FIGURE_WIDTH_INCHES, FIGURE_WIDTH_INCHES * height / WIDTH), dpi=DPI)
        ax = fig.add_axes((0, 0, 1, 1))
        ax.set_xlim(0, WIDTH)
        ax.set_ylim(height, 0)
        ax.axis("off")
        for operation in self.operations:
            operation(ax)
        fig.savefig(out, dpi=DPI, facecolor="white")
        plt.close(fig)


class Box:
    def __init__(self, x: float, top: float, width: float, height: float) -> None:
        self.x, self.top, self.width, self.height = x, top, width, height
        self.right, self.bottom = x + width, top + height
        self.cx, self.cy = x + width / 2, top + height / 2


def row_height(*specs: tuple[float, str, list[str], list[str]]) -> float:
    """The height of the tallest of several boxes, given as (width, title, body, path)."""
    return max(box_lines(*spec)[1] for spec in specs)


def draw(out: Path) -> None:
    d = Diagram()
    left, right = 26.0, 1626.0
    in_left, in_right = left + PANEL_PAD, right - PANEL_PAD
    full = in_right - in_left

    # heading and legend
    d.text(left + 3, 22, "EstimatingUd pipeline: from primate genome alignments to the deleterious mutation rate $U_d$", "head")
    d.text(right, 26, STATUS, "body", align="right", colour=GREY)
    x = left + 3
    for kind, label in LEGEND:
        face, edge, style = STYLES[kind]
        d.rectangle(x, 72, 34, 21, face, edge, style, rounding=4.0)
        d.text(x + 43, 73, label, "subhead")
        x += 43 + text_width(label, "subhead") + 44

    # 1. get the data
    p1_top = 128.0
    y = d.panel_head(left, p1_top, right - left, "1   Get the data",
                     "eti and ud commands; downloads run one SLURM array task per chromosome (1–22, X, Y)")
    ensembl = (440.0, "Ensembl release 114",
               ["10-primate EPO whole-genome alignment, with gene and repeat annotation. Three species are used: "
                "Human, Chimpanzee, Orangutan."], [])
    install = (380.0, "eti download · eti install",
               ["Builds a local, queryable copy of the alignment and annotation."], ["install/"])
    coords = (600.0, "ud genic-coords · ud intergenic-coords · ud rna-coords",
              ["Coordinates from the annotation: UTR exons and merged gene spans of the protein-coding genes; the "
               "space between gene spans split into proximal 5′ and 3′ (3 kb upstream or downstream, by gene strand) "
               "and distal (the rest); the RNA genes that lie outside gene spans."],
              ["genic_coordinates/  ·  intergenic_coordinates/  ·  rna_coordinates/"])
    height = row_height(ensembl, install, coords)
    b_ensembl = d.box("files", in_left, y, *ensembl, height=height)
    b_install = d.box("eti", 545.0, y, *install, height=height)
    b_coords = d.box("ud", in_right - coords[0], y, *coords, height=height)
    d.arrow([(b_ensembl.right, b_ensembl.cy), (b_install.x, b_install.cy)])
    d.arrow([(b_install.right, b_install.cy), (b_coords.x, b_coords.cy)])

    regions = [
        (215.0, "cds", ["eti homologs: one-to-one orthologous protein-coding sequences, not yet aligned."]),
        (262.0, "utr5 · utr3 · introns",
         ["eti alignments over the UTR exons, and over merged gene spans with every exon masked; all repeats masked "
          "with \"?\"."]),
        (240.0, "intronsAR",
         ["Merged gene spans; everything masked except ancestral repeats (LTR, LINE, SINE, DNA transposons)."]),
        (262.0, "intergenicAR (neutral reference)",
         ["Outside protein-coding gene spans; everything masked except ancestral repeats. Assumed free of selection."]),
        (272.0, "proximal5IG · proximal3IG · distalIG",
         ["Outside protein-coding gene spans; RNA genes and all repeats masked."]),
        (238.0, "intergenic_RNA",
         ["RNA genes outside protein-coding gene spans, introns and exons; all repeats masked."]),
    ]
    y = b_ensembl.bottom + 104.0
    gap = (full - sum(region[0] for region in regions)) / (len(regions) - 1)
    height = row_height(*[(width, title, body, []) for width, title, body in regions])
    region_boxes, x = [], in_left
    for width, title, body in regions:
        region_boxes.append(d.box("eti", x, y, width, title, body, height=height))
        x += width + gap
    bus = b_ensembl.bottom + 56.0
    d.arrow([(b_install.cx, b_install.bottom), (b_install.cx, bus)], head=False)
    d.arrow([(region_boxes[0].cx, bus), (region_boxes[-1].cx - 20, bus)], head=False)
    for number, region in enumerate(region_boxes):
        drop = region.cx if number == 0 else region.cx - 20
        d.arrow([(drop, bus), (drop, region.top)])
    gold_bus = b_ensembl.bottom + 28.0
    d.arrow([(b_coords.cx, b_coords.bottom), (b_coords.cx, gold_bus)], colour=GOLD, style="--", head=False)
    d.arrow([(region_boxes[1].cx + 20, gold_bus), (region_boxes[-1].cx + 20, gold_bus)], colour=GOLD, style="--", head=False)
    for region in region_boxes[1:]:
        d.arrow([(region.cx + 20, gold_bus), (region.cx + 20, region.top)], colour=GOLD, style="--")
    d.text(region_boxes[-1].cx + 30, bus + 12, "coordinates", "body", colour=GOLD)

    raw = d.box("files", in_left, region_boxes[0].bottom + ARROW_GAP, full,
                "Raw alignment fragments: one folder per region and chromosome (terabytes, stored outside the repository)",
                [], ["$DATA_HUMCHIMPORANGOR114/<region>/alldata_chrm<chr>/"])
    for region in region_boxes:
        d.arrow([(region.cx, region.bottom), (region.cx, raw.top)])
    p1_bottom = raw.bottom + PANEL_PAD
    d.panel(left, p1_top, right - left, p1_bottom)

    # the two columns below
    col_right = 976.0
    col2_left = 1034.0
    left_width = col_right - PANEL_PAD - in_left
    c2_left = col2_left + PANEL_PAD
    c2_width = in_right - c2_left

    # 2. filter and concatenate
    p2_top = p1_bottom + 52.0
    y = d.panel_head(left, p2_top, col_right - left, "2   Filter and concatenate",
                     "ud commands, per chromosome; each stage is run in a single-nucleotide and a trinucleotide version")
    stage1 = (350.0, "Stage 1 · ud align-cds",
              ["cds: keep the three species, trim stop codons, codon-align, drop positions with gaps or masked bases."], [])
    stage3 = (left_width - 350.0 - 20.0, "Stage 3 · ud filter-noncds  (there is no stage 2)",
              ["The nine non-cds regions: keep the three species, remove the 6 columns on each side of every gap (the "
               "gap flank), then drop gapped or masked positions."], [])
    height = row_height(stage1, stage3)
    b_stage1 = d.box("ud", in_left, y, *stage1, height=height)
    b_stage3 = d.box("ud", in_left + 370.0, y, *stage3, height=height)
    d.arrow([(b_stage1.cx, raw.bottom), (b_stage1.cx, p2_top)])
    d.arrow([(b_stage3.cx, raw.bottom), (b_stage3.cx, p2_top)])
    filtered = d.box("files", in_left, b_stage1.bottom + ARROW_GAP, left_width,
                     "Ten filtered three-species alignments per chromosome", [],
                     ["cds:  cds/chrm<chr>/{singlent,trinucleotide}_filtered.fa",
                      "non-cds:  <region>/chrm<chr>/{singlent,trinucleotide}_filtered_gapflank_6bpomitted.fa, with an "
                      "_alnstat file (the alignment length) and a _stretches table (where the kept columns lie on the genome)"])
    d.arrow([(b_stage1.cx, b_stage1.bottom), (b_stage1.cx, filtered.top)])
    d.arrow([(b_stage3.cx, b_stage3.bottom), (b_stage3.cx, filtered.top)])
    p2_bottom = filtered.bottom + PANEL_PAD
    d.panel(left, p2_top, col_right - left, p2_bottom)

    # 3a. constraint
    p3a_top = p2_bottom + 52.0
    y = d.panel_head(left, p3a_top, col_right - left, "3a   How strongly is each region conserved?")
    b_fit = d.box("ud", in_left, y, left_width, "Stage 4 · ud fit",
                  ["Fits a substitution model to each region on the Human–Chimpanzee–Orangutan tree by maximum "
                   "likelihood (cogent3). Single-nucleotide version: general non-reversible model (GN). Trinucleotide "
                   "version: 64-state model with a CpG-deamination rate (GT_CpG_ss); for cds, a codon model that also "
                   "estimates ω, the relative rate of amino-acid-changing substitutions (GNC_CpG_ss)."],
                  ["<region>/chrm<chr>/sm_output/{singlent,trinucleotide}_lh_gapflank_6bpomitted.pickle   (cds: …_lh.pickle)"])
    d.arrow([(500.0, filtered.bottom), (500.0, p3a_top)])
    b_constraint = d.box("ud", in_left, b_fit.bottom + ARROW_GAP, left_width, "Stage 5 · ud constraint",
                         ["Expected number of substitutions (ENS) on the Human branch, computed twice for every region "
                          "and chromosome: with the region’s own fitted rates, and with the neutral intergenicAR rates "
                          "(its stage 4 fit, same filter) applied to the region’s own sequence composition.",
                          r"=constraint = (ENS$_{neutral}$ − ENS$_{region}$) / ENS$_{neutral}$",
                          "Also the mean ± SEM of the constraint over chromosomes 1–22, a negative value counted as 0."],
                         ["results/tables/by_chromosome/{singlent,trinuc}_{ENS,constraint,constraint_mean_sem}_gapflank_6bpomitted.csv"])
    d.arrow([(500.0, b_fit.bottom), (500.0, b_constraint.top)])
    b_nb02 = d.box("notebook", in_left + 375.0, b_constraint.bottom + ARROW_GAP, left_width - 375.0,
                   "Notebook 02 · constraint per region",
                   ["Plots the mean ± SEM of the constraint of the nine regions, for both models."],
                   ["results/figures/by_chromosome/constraint_by_region_gapflank_6bpomitted.png"])
    d.arrow([(b_nb02.cx, b_constraint.bottom), (b_nb02.cx, b_nb02.top)])

    # 3b. mutation supply
    y = d.panel_head(col2_left, p2_top, right - col2_left, "3b   How many mutations arrive?",
                     "Trinucleotides are counted on two sets of positions, which give two $U_T$")
    b_genome = d.box("files", c2_left, y, c2_width, "Human genome and annotation",
                     ["The Human genome with its gene and repeat annotation, from the local copy of step 1, and the "
                      "coordinate tables."],
                     ["install/  ·  genic_coordinates/  ·  intergenic_coordinates/  ·  rna_coordinates/"])
    count_width = (c2_width - 18.0) / 2
    sites = (count_width, "ud triplets-sitesin-trinucmodel",
             ["Counts the Human trinucleotides only at the positions of the filtered trinucleotide alignments, the "
              "ones the constraint is measured on. Nine regions. Gives the lower $U_T$."],
             ["human_triplets_sitesin_trinucmodel_gapflank_6bpomitted/chrm<chr>.csv"])
    genome = (count_width, "ud human-triplets",
              ["Counts the Human trinucleotides at every annotated position of a region on the genome: the ten "
               "regions and the rest of the genome (other). Gives the upper $U_T$."],
              ["human_triplets/chrm<chr>.csv"])
    height = row_height(sites, genome)
    y = max(b_genome.bottom + ARROW_GAP, filtered.cy - height / 2)
    b_sites = d.box("ud", c2_left, y, *sites, height=height)
    b_whole = d.box("ud", c2_left + count_width + 18.0, y, *genome, height=height)
    d.arrow([(b_sites.cx, b_genome.bottom), (b_sites.cx, b_sites.top)])
    d.arrow([(b_whole.cx, b_genome.bottom), (b_whole.cx, b_whole.top)])
    channel = (col_right + col2_left) / 2
    d.arrow([(filtered.right, filtered.cy), (channel, filtered.cy), (channel, b_sites.cy), (b_sites.x, b_sites.cy)])
    b_mutability = d.box("ud", c2_left, b_sites.bottom + ARROW_GAP, c2_width, "ud mutability",
                         ["Weights every trinucleotide by its relative mutability (Oman et al. 2022) and rescales so "
                          r"that the mean mutation rate over the counted positions is $1.34\times10^{-8}$ per site per "
                          "generation.",
                          r"$U_{T,r}$ = 2 × (rate summed over the positions of region $r$), chromosomes 1–22.",
                          "Run once for each count (--sites wholegenome, --sites sitesin_trinucmodel)."],
                         ["results/tables/by_chromosome/*_UTwholegenome.csv", "results/tables/by_chromosome/*_sitesin_trinucmodel_gapflank_6bpomitted.csv"])
    d.arrow([(b_sites.cx, b_sites.bottom), (b_sites.cx, b_mutability.top)])
    d.arrow([(b_whole.cx, b_whole.bottom), (b_whole.cx, b_mutability.top)])
    b_nb04 = d.box("notebook", c2_left + 190.0, b_mutability.bottom + ARROW_GAP, c2_width - 190.0,
                   "Notebook 04 and its _sitesin_trinucmodel copy",
                   ["Plot the mutation rate and $U_T$ of each region."], [])
    d.arrow([(b_nb04.cx, b_mutability.bottom), (b_nb04.cx, b_nb04.top)])

    columns_bottom = max(b_nb02.bottom, b_nb04.bottom) + PANEL_PAD
    d.panel(left, p3a_top, col_right - left, columns_bottom)
    d.panel(col2_left, p2_top, right - col2_left, columns_bottom)

    # 4. combine
    p4_top = columns_bottom + 52.0
    y = d.panel_head(left, p4_top, right - left, "4   Combine")
    b_uobs = d.box("ud", in_left, y, full, "ud uobs",
                   [r"=$U_{obs}$ = $\Sigma_r\,\Sigma_c$ $C_{r,c}$ × $U_{T,r,c}$     (the nine regions $r$ with a constraint, "
                    r"chromosomes $c$ = 1–22)",
                    "Uses the constraint of the trinucleotide model; intergenicAR adds nothing because it is the neutral "
                    "reference. Run once for each $U_T$ (--sites)."],
                   ["results/tables/by_chromosome/Uobs_*_UTwholegenome_gapflank_6bpomitted.csv  ·  "
                    "Uobs_*_sitesin_trinucmodel_gapflank_6bpomitted.csv"])
    from_constraint = in_left + 180.0
    from_mutability = c2_left + 90.0
    d.arrow([(from_constraint, b_constraint.bottom), (from_constraint, b_uobs.top)])
    d.arrow([(from_mutability, b_mutability.bottom), (from_mutability, b_uobs.top)])
    result = (820.0, "Deleterious mutation rate: two bounds on $U_{obs}$",
              ["New deleterious mutations per diploid genome per generation, reported as a pair.",
               "Upper bound: $U_T$ across the whole genome. The positions that are in no filtered alignment are given "
               "the constraint measured on the others.",
               "Lower bound: $U_T$ on the sites in the trinucleotide model. Only the positions the constraint was "
               "measured on are counted."], [])
    compare = (345.0, "ud compare-sites",
               ["Sets the two methods side by side: positions, mutation rate, $U_T$ and $U_{obs}$ of each region."],
               ["results/tables/by_chromosome/UT_methods_comparison_sitesin_trinucmodel_gapflank_6bpomitted.csv"])
    nb05 = (full - 820.0 - 345.0 - 2 * 40.0, "Notebook 05 and its _sitesin_trinucmodel copy",
            ["Plot the share of each region in the positions, in $U_T$ and in $U_{obs}$."],
            ["proportions_by_region_*.png and mutrate_by_region_*.png in results/figures/by_chromosome/"])
    height = row_height(result, compare, nb05)
    y = b_uobs.bottom + ARROW_GAP
    b_result = d.box("result", in_left, y, *result, height=height)
    b_compare = d.box("ud", b_result.right + 40.0, y, *compare, height=height)
    b_nb05 = d.box("notebook", b_compare.right + 40.0, y, *nb05, height=height)
    d.arrow([(b_result.cx, b_uobs.bottom), (b_result.cx, b_result.top)])
    d.arrow([(b_result.right, b_result.cy), (b_compare.x, b_compare.cy)])
    d.arrow([(b_nb05.cx, b_uobs.bottom), (b_nb05.cx, b_nb05.top)])
    p4_bottom = b_result.bottom + PANEL_PAD
    d.panel(left, p4_top, right - left, p4_bottom)

    # not part of U_obs
    y = p4_bottom + 34.0
    half = (right - left - 24.0) / 2
    quality = (half, "Side branch · ud quality  (no longer used)",
               ["Asked whether poorly aligned stretches inflate the neutral reference: raw intergenicAR fragments are "
                "cut into 60-column windows, windows with a low sum-of-pairs alignment score are discarded and the "
                "trinucleotide model is refitted. The gap flank of stage 3 took its place."],
               ["docs/by_chromosome/pipeline_qualityaligned.md"])
    others = (half, "Other commands · ud regions-bed · ud methylation-*",
              ["Where the regions lie on the genome, as BED files, and the sperm CpG methylation of the genome per "
               "site and per window. Neither enters $U_{obs}$."],
              ["docs/deSenaMethylation/methylation_data.md"])
    height = row_height(quality, others)
    d.box("aside", left, y, *quality, height=height)
    d.box("aside", left + half + 24.0, y, *others, height=height)

    d.save(y + height + 30.0, out)


if __name__ == "__main__":
    target = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[1] / "docs" / "by_chromosome" / "pipeline_diagram.png"
    draw(target)
    print(target)
