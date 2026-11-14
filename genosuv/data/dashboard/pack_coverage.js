/* Pack 'coverage': layout (grid spans) for the panels the builder computes. Rendering uses the shared renderers in core.js, chosen by each panel's `type`. */
GS.pack({id:'coverage',title:'Vaccine and antibody coverage baseline',tabs:[
 {id:'summary',panels:[{id:'cov_mix',wide:5},{id:'cov_identity',wide:7},{id:'cov_contacts',wide:7},{id:'cov_flags_summary',wide:5}]},
 {id:'inserts',panels:[{id:'ins_subs',wide:12},{id:'ins_region',wide:6},{id:'ins_detail',wide:6}]},
 {id:'mabs',panels:[{id:'mab_sites',wide:6},{id:'mab_class',wide:6},{id:'mab_examined',wide:12}]},
 {id:'glycans',panels:[{id:'gly_events',wide:7},{id:'gly_counts',wide:5},{id:'gly_overlap',wide:12}]},
 {id:'tcell',panels:[{id:'tc_groups',wide:5},{id:'tc_conservation',wide:7},{id:'tc_variants',wide:7},{id:'tc_allele',wide:5},{id:'tc_hla',wide:12},{id:'tc_details',wide:12}]},
 {id:'place',panels:[{id:'geo_xtab',wide:7},{id:'geo_flags',wide:5}]},
 {id:'flags',panels:[{id:'flags_table',wide:12},{id:'flags_missing',wide:6},{id:'limits',wide:6}]}
]});
