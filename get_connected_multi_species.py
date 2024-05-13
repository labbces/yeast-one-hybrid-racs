#!/usr/bin/env python3

import argparse
import networkx as nx

version = 0.01
parser = argparse.ArgumentParser(description='Recovers connections between selected genes and TFs in a network', add_help=True)
parser.add_argument('-v', '--version', action='version', version=version)
parser.add_argument('--verbose', action='store_true', help='Verbose output')
parser.add_argument('--ref_network', dest='ref_network_file', metavar='ref_network.txt',
                    type=str, help='File with a reference network generated with pcc.py (LSTrAP)',
                    required=True)
parser.add_argument('--network_list', dest='network_list_file', metavar='network_list.txt',
                    type=str, help='File with list of networks generated with pcc.py (LSTrAP)',
                    required=True)
parser.add_argument('--orthogroups', dest='orthogroups_file', metavar='Orthogroups.txt',
                    type=str, help='File with orthogroups from orthofinder',
                    required=True)
parser.add_argument('--pcc_cutoff', dest='pcc_cutoff', metavar='0.7', default=0.7,
                    type=float, help='PCC cutoff to consider in network analysis',
                    required=False)
parser.add_argument('--limit', dest='limit', metavar='40', default=40,
                    type=int, help='Limit of links to consider in network analysis',
                    required=False)
parser.add_argument('--tf_list', dest='tf_list_file', metavar='tf_list.txt',
                    type=str, help='TF gene list (one gene per line)',
                    required=True)
parser.add_argument('--gene_list', dest='gene_list_file', metavar='gene_list.txt',
                    type=str, help='Target gene list (one gene per line)',
                    required=True)
parser.add_argument('--out', dest='out_prefix', metavar='out', default='out',
                    type=str, help='Output prefix for network analysis',
                    required=False)

args = parser.parse_args()

ref_network_file = args.ref_network_file
extra_network_list = args.network_list_file
pcc_cutoff = args.pcc_cutoff
limit = args.limit
tf_list_file = args.tf_list_file
gene_list_file = args.gene_list_file
out_prefix = args.out_prefix
orthogroups_file = args.orthogroups_file

ref_network = nx.Graph()

with open(ref_network_file) as fin:
    print(f'Reading network...')
    for linenr, line in enumerate(fin):
        try:
            query, hits = line.strip().split(' ')
            query = query.replace(':', '')
        except ValueError:
            print("Error parsing line %d: \"%s\"" % (linenr, line))
            continue

        for i, h in enumerate(hits.split('\t')):
            try:
                name, value = h.split('(')
                value = float(value.replace(')', ''))
                if value >= pcc_cutoff:
                    if i <= limit:
                        ref_network.add_edges_from([(query,
                                                name,
                                                {'pcc': value, 'score': i})
                                                ])
            except ValueError as e:
                print(f'Skipping {i}, {str(h)}\n')

species_list = []

with open(extra_network_list) as fin:
    for network_path in fin:
        species_code, network_path = network_path.rstrip("\n").split("\t")
        if species_code not in species_list:
            species_list.append(species_code)
        locals()[species_code+"_network"] = nx.Graph()

        with open(network_path) as fin:
            print(f'Reading network...')
            for linenr, line in enumerate(fin):
                try:
                    query, hits = line.strip().split(' ')
                    query = query.replace(':', '')
                except ValueError:
                    print("Error parsing line %d: \"%s\"" % (linenr, line))
                    continue

                for i, h in enumerate(hits.split('\t')):
                    try:
                        name, value = h.split('(')
                        value = float(value.replace(')', ''))
                        if value >= pcc_cutoff:
                            if i <= limit:
                                locals()[species_code+"_network"].add_edges_from([(query,
                                                        name,
                                                        {'pcc': value, 'score': i})
                                                        ])
                    except ValueError as e:
                        print(f'Skipping {i}, {str(h)}\n')


tf_list = []

with open(tf_list_file) as nf:
    for line in nf:
        tf_gene, tf_annotation = line.rstrip('\n').split('\t')
        if tf_gene not in tf_list:
            tf_list.append(tf_gene)
            if tf_gene in ref_network.nodes():
                ref_network.nodes[tf_gene]['annotation'] = tf_annotation
            else:
                ref_network.add_node(tf_gene, annotation=tf_annotation)

out_file = f'{out_prefix}_selected_pairs.txt'

gene_list = []

with open(gene_list_file) as nf:
    for line in nf:
        gene = line.rstrip('\n')
        if gene not in gene_list:
            gene_list.append(gene)
        if gene not in ref_network.nodes():
            continue

gene_orthogroup = {}
all_relevant_genes = []

pairs_out_file = open(out_file, 'w')

with open(orthogroups_file) as of:
    for line in of:
        orthogroup, genes = line.rstrip('\n').split(': ')
        for gene in genes.split(' '):
            if orthogroup in gene_orthogroup.keys():
                gene_orthogroup[orthogroup]["genes"].append(gene)
            else:
                gene_orthogroup[orthogroup] = {}
                gene_orthogroup[orthogroup]["genes"] = [gene]
            if (gene in ref_network.nodes) and (gene in tf_list):
                gene_orthogroup[orthogroup]["has_tf"] = True
            if (gene in ref_network.nodes) and (gene in gene_list):
                gene_orthogroup[orthogroup]["important_gene_og"] = True

for orthogroup in gene_orthogroup.keys():
    if "important_gene_og" in gene_orthogroup[orthogroup].keys():
        all_relevant_genes.extend(gene_orthogroup[orthogroup]["genes"])
        for important_gene in gene_orthogroup[orthogroup]["genes"]:
            if important_gene in ref_network.nodes:
                for edge in nx.edges(ref_network, nbunch=important_gene):
                    for key in gene_orthogroup.keys():
                        if 'has_tf' in gene_orthogroup[key].keys():
                            if edge[1] in gene_orthogroup[key]["genes"]:
                                pairs_out_file.write(f'reference\t{important_gene}\t{orthogroup}\t{edge[1]}\t{key}\t{ref_network.edges[edge]["pcc"]}\n')

for species_code in species_list:
    for extra_species_gene in locals()[species_code+"_network"].nodes:
        if extra_species_gene in all_relevant_genes:
            for orthogroup in gene_orthogroup.keys():
                if "important_gene_og" in gene_orthogroup[orthogroup].keys():
                    if extra_species_gene in gene_orthogroup[orthogroup]["genes"]:
                        for edge in nx.edges(locals()[species_code+"_network"], nbunch=extra_species_gene):
                            for key in gene_orthogroup.keys():
                                if 'has_tf' in gene_orthogroup[key].keys():
                                    if edge[1] in gene_orthogroup[key]["genes"]:
                                        pairs_out_file.write(f'{species_code}\t{extra_species_gene}\t{orthogroup}\t{edge[1]}\t{key}\t{locals()[species_code+"_network"].edges[edge]["pcc"]}\n')

pairs_out_file.close()