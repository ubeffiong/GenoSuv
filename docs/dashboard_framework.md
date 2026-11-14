# Dashboard framework (packs and panels)

`genosuv dashboard RESULTS --kind lineage|assays|...|all` writes ONE self-contained HTML file (no network, works offline) from a results folder, plus the restricted `dashboard_id_map.tsv`.
Python computes every number; the page only draws them. Code: `genosuv/dashboard/` (Python), `genosuv/data/dashboard/` (`template.html`, `style.css`, `core.js`, `pack_<kind>.js`).

## Add a pack
1. Python: write `build(R, **opts) -> dict` returning `common.pack_payload(id, title, tabs, panels, rules)` (`R` is a `common.Results`). Register it: put `PACK = {"kind": "assays", "build": build, "js": "pack_assays.js"}` in a module listed in `dashboard.OPTIONAL_PACK_MODULES`, or call `dashboard.register(kind, build, js_file)`.
2. JS: `genosuv/data/dashboard/pack_<kind>.js` calls `GS.pack({id, title, tabs:[{id, panels:[{id, wide, render?}]}]})`. `wide` = grid columns of 12. `render(el, data, ctx)` is optional: without it the shared renderer for `data.type` runs. New drawing code goes in `GS.renderer('mytype', (el, data, ctx) => ...)`.
3. Add the new file name to `pyproject.toml` package-data if it is outside `data/dashboard/*`. Add a test that builds the pack on a fixture and checks each panel's status.

## Add a panel
Write `def p_xxx(S): ...` returning `common.ok(id, title, caption, type=..., ..., table=common.table_of(cols, rows), note=...)`, `common.not_assessed(id, title, need, setting)` or `common.insufficient(id, title, n, minimum)`. Rules: no invented data; every `ok` panel carries `table` (the numbers plotted: it becomes the Table view and the CSV); wrap risky panels so an exception turns into `not_assessed`.

## Privacy rules (non-negotiable)
* Sample rows use `R.labels(sample_id)` (S001...); lab IDs never appear unless `show_ids` is set. The key goes to `dashboard_id_map.tsv` only.
* Any count of people by place, period, lineage or other person attribute below `R.k` is pooled with `pool_small`/`compose` (never hidden next to a shown total). Lab-operational counts (QC tiers, failure reasons) are not about persons and are not pooled.
* State level by default; LGA only when `geo_level = lga`. Dates to the month at most. No free text.
* Honesty: a clustering label is never called a lineage (`R.lineage_field()`); segments are never collapsed; thresholds are captioned as operational defaults; screens are called screens.

## JSON contract (`dashboard.build`)
`{schema:1, meta:{run, pathogen:{id,name,segments}, generated, version, n_samples, k, geo_level, show_ids, params_hash, versions[], banner}, packs:[{id, title, strip:[{l,v}], cats:[...], tabs:[{id, title, kpis:[{l,v,n}], panels:[panel ids]}], panels:{id: panel}, rules:[{title,text}], shared:{...}}]}`.
`panel = {id, title, caption, status: ok|not_assessed|insufficient, type, table:{columns,rows}, note, need, setting, n, minimum, ...type fields}`. Categories take their colour from `pack.cats` order (max 7 + 'Other'): never from rank.

## Front-end helpers (`ctx`, and `GS.draw.*` for pack code)
`ctx.H/S` (HTML/SVG element), `ctx.svg(el,w,h,label)`, `ctx.linear/band/ticks/extent`, `ctx.axisX/axisY/gridY`, `ctx.legend`, `ctx.table`, `ctx.tip` and `ctx.hover(node, html)`, `ctx.catColor`, `ctx.fmt`, `ctx.notAssessed`, `ctx.csvDownload/svgDownload/pngDownload`, `ctx.kpi`. Shared drawing: `GS.draw.hbars/heat/scatter/lineBand/layoutTree/drawTree`. Shared renderer types: `bars barspct barsn barsgrid heat matrix stackpct stackperiod table rarefaction profile hist forest scatter clock tiers mantel casesseq module tree tangle tiles drill cards_div novelty`.
Nextflow: `workflows/modules/dashboard.nf` process `DASHBOARD` takes a `kind` value. Browser check: `node tools/check_dashboard.js dashboard.html <screenshot prefix>`.
