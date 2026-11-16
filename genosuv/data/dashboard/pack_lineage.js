/* Pack 'lineage': layout (grid spans) for the panels the builder computes. Rendering uses the shared renderers in core.js, chosen by each panel's `type`. */
GS.pack({id:'lineage',title:'Genomic characterisation and lineage',tabs:[
 {id:'lineage',panels:[{id:'lineage_by_place',wide:6},{id:'tile_map',wide:6},{id:'explore',wide:12},{id:'lineage_drill',wide:5},{id:'temporal',wide:7},{id:'diversity',wide:4},{id:'tree',wide:8},{id:'novelty',wide:6},{id:'candidates',wide:6},{id:'rarefaction',wide:6},{id:'pairdist',wide:6}]},
 {id:'molecular',panels:[{id:'tanglegram',wide:12},{id:'gpc_sites',wide:6},{id:'gpc_baseline',wide:6},{id:'epitope_sites',wide:6},{id:'dnds',wide:6},{id:'epitope_burden',wide:6},{id:'segment_concordance',wide:12},{id:'mod_epitopes',wide:12}]},
 {id:'quality',panels:[{id:'completeness',wide:12},{id:'ct_scatter',wide:6},{id:'temporal_signal',wide:6},{id:'method_perf',wide:12},{id:'depth_profile',wide:12},{id:'mod_denovo',wide:12}]},
 {id:'spatiotemporal',panels:[{id:'growth',wide:6},{id:'cases_vs_seq',wide:6},{id:'migration',wide:12},{id:'mantel',wide:12},{id:'mod_beast',wide:12},{id:'mod_transmission',wide:12},{id:'mod_epimodels',wide:12}]},
 {id:'metadata',panels:[{id:'metadata_completeness',wide:6},{id:'quality_tiers',wide:6},{id:'cross_tool',wide:12},{id:'qc_fail',wide:6}]},
]});
