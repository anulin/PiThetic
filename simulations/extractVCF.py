# -*- coding: utf-8 -*-
import tskit

ts = tskit.load("cohort.trees")


nodes_to_keep = []
for i in range(20):
    ind = ts.individual(i)
    nodes_to_keep.extend(ind.nodes)

print(f"exported nodes: {sorted(nodes_to_keep)}")
print(f"all nodes: {len(nodes_to_keep)}")

ts_subset = ts.simplify(samples=nodes_to_keep)

print(f"indv: {ts_subset.num_individuals}")
print(f"nodes: {ts_subset.num_nodes}")
print(f"sites: {ts_subset.num_sites}")
print(f"seq: {ts_subset.reference_sequence}")
print([[int(v.site.position),v.frequencies()] for v in list(ts_subset.variants())[:20]])

ts_subset.write_vcf(open("cohort_20.vcf", "w"), contig_id="chr20")

