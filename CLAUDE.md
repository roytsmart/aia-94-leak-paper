# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Overview

`aia-94-leak-paper` is a **reproducible scientific article**, not a conventional
software library. The `aia_94_leak_paper` Python package programmatically generates
a complete AAS-journal LaTeX article (text, figures, tables, and numeric values)
reporting a visible light leak in the 94 Å channel of SDO/AIA.
Calling `aia_94_leak_paper.pdf()` produces the final `aia-94-leak.pdf`.

This is one package within the larger Kankelborg-Group workspace (see the parent
`../CLAUDE.md`). It follows the layout of `esis2-science-paper`, without that
repo's Sphinx docs, and with ruff for both linting and formatting.

## The article

The leak is measured four independent ways, and each gets its own section:

- **Photon noise.** On the disk, part of the 94 Å signal carries no photon
  noise; its map is a limb-darkened image of the photosphere.
- **Earth eclipses.** During ingress the atmosphere absorbs the EUV well before
  the visible disk sets, so the leak is seen alone. One ingress per season
  gives its history since 2010. The leak is read, not modeled: each
  ingress times its own setting near disk center, and in a window well
  before it two numbers are fit near disk center, the leak and the EUV
  left. Its shape (limb darkening, point spread function, pattern) is that
  of the whole Sun up, `thick_filter.disk` and `thick_filter.shading`.
- **Independent checks.** The thick focal-plane filter (1000 Å more Zr)
  stops all but about a twentieth of it, as its metal would stop visible
  light, by the noise of the frames through each filter and by the leak the
  eclipses expect, on the run through it of 2026-12-03, whose frames lack
  the band that its routine checks carry;
  the leak with the whole Sun up, from the frames through the thin filter
  less those through the thick one beside them at each end of that run
  (its wing, its edge at the edge of the field, and its own
  pattern across the detector: it is not seen through the flat field as the
  EUV is, and its pattern turns over at the limb; the eclipses are read with
  this shape, the disk of `thick_filter.disk` times `thick_filter.shading`,
  round beyond the limb);
  the images AIA takes without a focal-plane
  filter (`304_OPEN`, monitoring the visible light through the entrance
  filters) grow with it, at a constant ratio since 2019; the 304 Å channel
  (same telescope and CCD, aluminum focal-plane filter) has none.
- **Consequences and a correction.** DEMs (hot quiet Sun and coronal holes),
  Fe XVIII maps, the degradation calibration, and published results that show
  its symptoms.

Roy T. Smart is the corresponding author, then Charles C. Kankelborg.

## Rules

- **Every number in the prose is an `aastex.Variable`** defined in `_variables.py`.
  A number the analysis cannot supply yet is declared with `_pending()`, which
  renders as a bold `XX`, so the draft shows plainly what is still owed.
- Sections not yet written are drafted as an `outline` environment (defined in
  `_preamble.py`), which renders as a gray bulleted list, so the plan cannot be
  mistaken for the article.
- **Where the analysis lives.** Analysis specific to this article (the noise
  fits, the eclipse forward model, the comparison with the open-filter images) lives here as
  thin modules. Anything reusable may move down the stack (`sdo`, `utu`,
  `named-arrays`) only after the user agrees to the new library API.
- **Data.** AIA level 1 images come from JSOC (`aia.lev1_euv_12s`, by SUMS path
  through `drms`), the synoptic level 1.5 images for the DEMs from
  `jsoc1.stanford.edu/data/aia/synoptic`, AIA flat fields from
  `aia.flatfield` (its files, flat field and `DARK` alike, are upside down
  against level 1, so `_jsoc.flat` reverses their rows), and the images without a focal-plane filter from
  `aia.lev1` (`WAVE_STR='304_OPEN'`, segment `image_lev1`). Cache downloads,
  keep the number of parallel requests to JSOC small (it answers 12 at once
  with HTTP 503), and keep `aia.lev1` queries to short windows: month-long
  ones with a `WAVE_STR` condition time out or are killed.
- **The archives.** Each of `eclipses` (the ingresses in level 0, put back
  from level 1 with the flat field and `DARK` of each frame's `FLAT_REC`,
  binned 16 x 16, with the 94 Å flat field; the leak is read in level 0, with
  the shape that `thick_filter` measures and not the flat field),
  `noise` (the noon runs, reduced to statistics per region), `filters` (the
  noise of the same frames as `thick_filter`, through each focal-plane
  filter at each end of the run, reduced the same way as `noise`),
  `thick_filter` (the 94 Å frames on each side of each end of the run through
  the thick filter on 2026-12-03, with the shutter-closed frames of that
  week and the flat fields of both filters, in level 0, binned 16 x 16; a
  single FITS file, so no `pack`),
  `entrance` (one image a month without a focal-plane filter, binned
  16 x 16), `dems` (the six coronal channels at noon, binned to 4.8
  arcsec, with the 94 Å flat field), and `flats` (which 94 Å flat field level 1
  names when, through each focal-plane filter, with its value at disk center;
  a single ECSV file, so no `pack`) is built from JSOC by `python -m aia_94_leak_paper.<name> build` (needs
  `.[data]`), bundled by `... pack`, and published as an asset of the release
  named by `<name>.version`; the article reads them through `<name>.load`,
  which downloads the asset once and checks its SHA-256. A change to what a
  builder writes is a new release and a new `version`/`sha256`, never a
  replaced asset.

## Commands

Run from this package directory:

```bash
pip install -e .[test]          # install for development
pytest                          # run tests; test_pdf compiles the LaTeX → PDF
ruff format                     # format (CI enforces --check)
ruff check                      # lint (CI enforces)
```

Building the PDF requires a **LaTeX installation** with `latexmk`: the TeX Live
packages in `.github/texlive.txt`, which CI installs from CTAN and caches on a
hash of that list (add a package there when the article starts to use one). Without `latexmk`,
`pylatex` falls back to a single `pdflatex` pass and the bibliography is
silently missing; `test_pdf` checks for this.

## Architecture

The whole article is assembled in `_document.py`: `document()` builds an
`aastex.Document`, appending acronyms, variables, title, authors, abstract,
keywords, each section, and finally the bibliography (`sources.bib`). `pdf()`
renders it.

- **`sections/`**: each module returns an `aastex.Section` (or `aastex.Abstract`).
  Prose lives here as raw LaTeX strings (with `\cite`, `\ref`, equations) and
  embeds figures/tables by calling the corresponding factory.
- **`figures/`**: each module builds a matplotlib figure and wraps it in an
  `aastex.Figure`/`FigureStar` with a caption.
- **`tables/`**: factories returning `aastex.Table` objects.
- **`correction/`**: the table of the leak for `aiapy`, in the layout of the
  AIA degradation table, with rows ending at each eclipse and at each change
  of the flat field (`flats`), made from the eclipse fits and the
  thick-filter measurement. `python -m aia_94_leak_paper.correction write
  --output DIR` writes it (ECSV, with units), and it is published as the
  asset of the release `leak-table-v{version}`, which `correction.url` and
  `correction.sha256` pin and a test compares number by number with
  `correction.table()`. When its numbers change, raise `version` and publish
  a new release; never replace a published asset. The table keeps what it
  was made from in its metadata (`state`: each eclipse's leak, the
  exponential, the PSF, the thick fraction, and `eclipses.revision`), so
  `python -m aia_94_leak_paper.correction update` (run by the backup-files
  CI of `aiapy`) can carry a published table on to later eclipse seasons
  (`eclipses.seasons`, middle day of each) and flat fields (`flats.extend`)
  without refitting: rows before the earlier table's last eclipse never
  change, and it writes the next `VER_NUM`, the longer flat history, the new
  eclipse files, and `report.md`. Raise `eclipses.revision` whenever a model
  change changes the leak it measures, `thick_filter.shading` included; an
  update refuses a table of another revision, so a new model means a new
  table from `write`.
- **`_variables.py`**: `aastex.Variable` LaTeX macros for every numeric value
  cited in the prose.
- **`_acronyms.py`**: `aastex.Acronym` definitions; prose uses `\ACRONYM` macros,
  and `\ACRONYMCapital` where the acronym opens a sentence.
- **`_preamble.py`**: custom commands: ion macros such as `\FeXVIII`, and a
  colored comment macro per author (`\roy`, `\charles`).

## Conventions

- Every module declares an explicit `__all__` and exposes functionality through small
  factory functions, re-exported up the package via `__init__.py`. To add a new
  figure/table/section: create `_name.py`, then add it to the subpackage `__init__.py`.
- Modules import the top-level package as `import aia_94_leak_paper` and reach back
  into it (`aia_94_leak_paper.figures.x()`) rather than deep relative imports.
- House style: `Figure~\ref`, `Section~\ref`, `Table~\ref`; `\eg,` with a comma;
  a tie `~` before every `\citep`; no em dashes in the prose.
- Cite only entries in `sources.bib`. Add new ones from the ADS BibTeX export
  (`/v1/export/bibtex`, token in `~/.ads/dev_key.txt`, never printed), keyed as
  first author and year (`Lemen2012`), rather than typing them by hand.
- Generated LaTeX/PDF output and caches are gitignored; never commit build artifacts.
- Stage explicit files with `git add`; never `git add` whole directories.
