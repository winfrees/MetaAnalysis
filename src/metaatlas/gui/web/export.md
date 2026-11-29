# Web readiness: export

Figures, specifications, reports, tables and RO-Crates.

**View-model:** `metaatlas.gui.viewmodels.ExportVM` (no Qt).

## Endpoints

None of its own (it uses the other sections' data).

## Plot specifications

any plot shown in another section

## Desktop-only

Figures are drawn by matplotlib (`gui.mplrender`) on the desktop; a web client exports the same specification with Vega-Lite (SVG / PNG) or asks the server. The RO-Crate copies a run folder on the machine that holds the store (in a browser: a server endpoint that returns a zip, M8).
