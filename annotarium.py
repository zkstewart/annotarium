#!/usr/bin/env python3

# annotarium.py provides an interace to several tools intended to
# work with gene annotations in GFF3 or FASTA or any other relevant file format
# Copyright (C) 2026 Zachary Kenneth Stewart

# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.

# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.

# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

import os, argparse, sys

sys.path.append(os.path.dirname(os.path.abspath(__file__)))
from modules.validation import validate_ap, \
    validate_as, validate_as_homology_pair, validate_as_phase, validate_as_scaffold, \
    validate_at, validate_at_filter, validate_at_goseq, validate_at_ids, validate_at_tx2gene, \
    validate_b, validate_b_tx2gene, validate_b_filter, validate_b_to, validate_b_to_homologs, \
    validate_c, validate_c_reformat, \
    validate_d, validate_d_resolve, \
    validate_f, validate_f_chunk, validate_f_concat, validate_f_explode, validate_f_filter, validate_f_gaps, validate_f_grabber, validate_f_ids, validate_f_lengths, validate_f_rc, validate_f_rename, validate_f_setops, validate_f_slice, validate_f_softmask, validate_f_stats, \
        validate_f_to, validate_f_to_fasta, validate_f_to_msa, \
    validate_g, validate_g_annotate, validate_g_filter, validate_g_merge, validate_g_pcr, \
        validate_g_relabel, validate_g_rc, validate_g_sort, validate_g_stats, \
    validate_g_to, validate_g_to_tsv, validate_g_to_fasta, validate_g_to_gff3, \
    validate_g_mp, validate_g_mp_reformat, validate_g_mp_resolve, \
    validate_irf, \
    validate_p, validate_p_annotate, validate_p_to, validate_p_to_bedpe, \
    validate_qc, validate_qc_compleasm, validate_qc_compleasm_set_optimise, validate_qc_compleasm_tabulate, \
        validate_qc_fasta, validate_qc_fasta_tabulate, validate_qc_fastqc, validate_qc_fastqc_tabulate, \
    validate_rm, validate_rm_classify, \
    validate_rnammer
from modules.annotable import annotable_filter, annotable_goseq, annotable_ids, annotable_tx2gene
from modules.assembly import assembly_homology_pair, assembly_phase, assembly_scaffold
from modules.blast import blast_filter, blast_tx2gene, blast_to_homologs
from modules.clustering import cluster_reformat
from modules.domains import domains_resolve
from modules.fasta import fasta_chunk, fasta_concat, fasta_explode, fasta_filter, fasta_gaps_to_bed, fasta_ids, fasta_lengths, fasta_rc, fasta_rename, fasta_setops, fasta_slice, fasta_softmask_to_bed, fasta_stats, \
    fasta_to_fasta
from modules.grabber import fasta_grabber
from modules.gff3 import gff3_annotate, gff3_filter, gff3_merge, gff3_pcr, gff3_relabel, gff3_rc, gff3_sort, gff3_stats, \
    gff3_mp_reformat, gff3_mp_resolve, \
    gff3_to_fasta, gff3_to_tsv, gff3_to_gff3
from modules.homologs import homologs_annotate, homologs_to_bedpe
from modules.irf import irf_to_gff3
from modules.msa import fasta_to_msa
from modules.qc import qc_compleasm_set_optimise, qc_compleasm_tabulate, qc_fasta_tabulate, qc_fastqc_tabulate
from modules.repeatmasker import repeatmasker_classify
from modules.rnammer import rnammer_reformat
from _version import __version__

def main():
    usage = """%(prog)s encapsulates a variety of annotation analysis tools for
    working with annotations in GFF3 format.
    """
    # Establish main parser
    p = argparse.ArgumentParser()
    
    # Set arguments shared by subparsers
    p.add_argument("-v", "--version",
                   action="version",
                   version="annotarium.py {version}".format(version=__version__))
    
    # Establish subparsers
    subParentParser = argparse.ArgumentParser(description=usage)
    subParentParser.add_argument("-v", "--version",
                                 action="version",
                                 version="annotarium.py {version}".format(version=__version__))
    
    subparsers = subParentParser.add_subparsers(dest="mode",
                                                required=True)
    
    # Apollo subparser
    apparser = subparsers.add_parser("apollo",
                                     parents=[p],
                                     add_help=False,
                                     help="Apollo file handling")
    apparser.set_defaults(func=apmain)
    
    subApolloParsers = apparser.add_subparsers(dest="apolloMode",
                                               required=True)
    
    # Apollo > rename mode
    arenameparser = subApolloParsers.add_parser("rename",
                                                parents=[p],
                                                add_help=False,
                                                help="Rename Apollo annotations")
    
    # Apollo > update mode
    aupdateparser = subApolloParsers.add_parser("update",
                                                parents=[p],
                                                add_help=False,
                                                help="Update genome based on Apollo artifacts")
    
    # Apollo > pipeline mode
    apipelineparser = subApolloParsers.add_parser("pipeline",
                                                  parents=[p],
                                                  add_help=False,
                                                  help="Automatically integrate Apollo GFF3 into existing GFF3")
    
    # Annotable subparser
    atparser = subparsers.add_parser("annotable",
                                    parents=[p],
                                    add_help=False,
                                    help="Annotation table (annotable) handling")
    atparser.set_defaults(func=atmain)
    
    subAnnotableParsers = atparser.add_subparsers(dest="annotableMode",
                                                  required=True)
    
    # Annotable > filter mode
    atfilterparser = subAnnotableParsers.add_parser("filter",
                                                    parents=[p],
                                                    add_help=False,
                                                    help="Filter annotable rows and/or hits")
    atfilterparser.add_argument("-i", dest="annotableFile",
                                required=True,
                                help="Location of annotable file")
    atfilterparser.add_argument("-o", dest="outputFileName",
                                required=True,
                                help="Write filtered annotable file to this location")
    atfilterparser.add_argument("--include", dest="include",
                                required=False,
                                nargs="+",
                                help="""Optionally, specify one or more strings and/or files listing
                                strings; only rows containing at least one of these (case sensitive)
                                in the --columns will be retained in the output""",
                                default=[])
    atfilterparser.add_argument("--exclude", dest="exclude",
                                required=False,
                                nargs="+",
                                help="""Optionally, specify one or more strings and/or files listing
                                strings; rows containing any of these (case sensitive) in the
                                --columns will be removed from the output; takes precedence over
                                --include""",
                                default=[])
    atfilterparser.add_argument("--columns", dest="columns",
                                required=False,
                                nargs="+",
                                help="""Optionally, specify one or more column headers to limit
                                --include and --exclude matching to; default == all columns""",
                                default=[])
    atfilterparser.add_argument("--evalue", dest="evalue",
                                required=False,
                                type=float,
                                help="""Optionally remove hits with worse than this evalue; rows
                                are retained even if all their hits are removed""",
                                default=None)
    atfilterparser.add_argument("--maxhits", dest="maxhits",
                                required=False,
                                type=int,
                                help="""Optionally filter to maximally this many hits per row;
                                applied after --evalue""",
                                default=None)
    
    # Annotable > goseq mode
    atgoseqparser = subAnnotableParsers.add_parser("goseq",
                                                   parents=[p],
                                                   add_help=False,
                                                   help="Extract GO terms from annotable")
    atgoseqparser.add_argument("-i", dest="annotableFile",
                               required=True,
                               help="Location of annotable file")
    atgoseqparser.add_argument("-o", dest="outputFileName",
                               required=True,
                               help="Write modified annotable file to this location")
    atgoseqparser.add_argument("--col", dest="columnHeader",
                               required=False,
                               help="""Optionally, specify the column header containing GO terms;
                               default == 'Best_mapped_GOs_+_parents'""",
                               default="Best_mapped_GOs_+_parents")
    atgoseqparser.add_argument("--null", dest="nullCharacter",
                               required=False,
                               help="""Optionally, specify the character that should indicate nulls
                               i.e., no GO terms; default == '0'""",
                               default="0")
    
    # Annotable > ids mode
    atidsparser = subAnnotableParsers.add_parser("ids",
                                                 parents=[p],
                                                 add_help=False,
                                                 help="Write annotable row identifiers")
    atidsparser.add_argument("-i", dest="annotableFile",
                             required=True,
                             help="Location of annotable file")
    atidsparser.add_argument("-o", dest="outputFileName",
                             required=True,
                             help="Location to write list of identifiers")
    
    # Annotable > tx2gene mode
    attx2gparser = subAnnotableParsers.add_parser("tx2gene",
                                                  parents=[p],
                                                  add_help=False,
                                                  help="Collapse annotable from transcript (mRNA) to gene-level")
    attx2gparser.add_argument("-i", dest="annotableFile",
                              required=True,
                              help="Location of annotable file")
    attx2gparser.add_argument("-g", dest="gff3File",
                              required=True,
                              help="Location of GFF3 enabling relation of mRNAs to their genes")
    attx2gparser.add_argument("-o", dest="outputFileName",
                              required=True,
                              help="Write modified annotable file to this location")
    
    # Assembly subparser
    asparser = subparsers.add_parser("assembly",
                                     parents=[p],
                                     add_help=False,
                                     help="Genome assembly handling")
    asparser.set_defaults(func=asmain)
    
    subAssemblyParsers = asparser.add_subparsers(dest="assemblyMode",
                                                 required=True)
    
    # Assembly > homology_pair mode
    ashomologyparser = subAssemblyParsers.add_parser("homology_pair",
                                                     parents=[p],
                                                     add_help=False,
                                                     help="Pair and orient contigs 1:1 with reference contigs")
    ashomologyparser.add_argument("-i", dest="phasingFile",
                                  required=True,
                                  help="Location of 'assembly phase' TSV file")
    ashomologyparser.add_argument("-f", dest="fastaFiles",
                                  required=True,
                                  nargs="+",
                                  help="Location of one or more FASTA files of contigs given to 'assembly phase'")
    ashomologyparser.add_argument("-r", dest="referenceFile",
                                  required=False,
                                  help="""Optionally, specify the location of the reference genome FASTA
                                  given to 'assembly phase' to write output in its order; default ==
                                  write output in the order of the -f file(s)""",
                                  default=None)
    ashomologyparser.add_argument("-o", dest="outputFileName",
                                  required=True,
                                  help="Location to write paired FASTA file")
    ashomologyparser.add_argument("--partition", dest="partition",
                                  required=False,
                                  type=int,
                                  help="""Optionally, specify a single partition to pair contigs from;
                                  default == pair contigs from all partitions""",
                                  default=None)
    ashomologyparser.add_argument("--multiline", dest="lineLength",
                                  required=False,
                                  type=int,
                                  help="""Optionally, specify the number of characters per line
                                  in the output; default == 0 for no multilining""",
                                  default=0)
    
    # Assembly > phase mode
    asphaseparser = subAssemblyParsers.add_parser("phase",
                                                  parents=[p],
                                                  add_help=False,
                                                  help="Partition contigs into haplotypes using a reference")
    asphaseparser.add_argument("-i", dest="inputFiles",
                               required=True,
                               nargs="+",
                               help="Location of one or more FASTA files of contigs to phase")
    asphaseparser.add_argument("-r", dest="referenceFile",
                               required=True,
                               help="Location of reference genome FASTA file")
    asphaseparser.add_argument("-o", dest="outputDirectory",
                               required=True,
                               help="Location to write output files")
    asphaseparser.add_argument("--ploidy", dest="ploidy",
                               required=True,
                               type=int,
                               help="Specify the number of haplotype partitions to optimise for")
    asphaseparser.add_argument("--minQ", dest="minQ",
                               required=False,
                               type=int,
                               help="""Optionally, specify the minimum MAPQ for an alignment
                               to be considered; default == 1""",
                               default=1)
    asphaseparser.add_argument("--minAlignLen", dest="minAlignLen",
                               required=False,
                               type=int,
                               help="""Optionally, specify the minimum alignment length
                               to be considered; default == 10000""",
                               default=10000)
    asphaseparser.add_argument("--penalty", dest="overlapPenalty",
                               required=False,
                               type=float,
                               help="""Optionally, specify the penalty for redundant reference
                               coverage within a partition; a contig is only assigned when the new
                               coverage it adds exceeds penalty * redundant coverage; default == 1.0""",
                               default=1.0)
    asphaseparser.add_argument("--preset", dest="preset",
                               required=False,
                               choices=["asm5", "asm10", "asm20"],
                               help="""Optionally, specify the minimap2 preset to use;
                               default == 'asm20'""",
                               default="asm20")
    asphaseparser.add_argument("--threads", dest="threads",
                               required=False,
                               type=int,
                               help="""Optionally, specify the number of threads to use for minimap2;
                               default == 1""",
                               default=1)
    asphaseparser.add_argument("--minimap2", dest="minimap2",
                               required=False,
                               help="""Optionally, specify the minimap2 executable file
                               if it is not discoverable in the path""",
                               default=None)
    
    # Assembly > scaffold mode
    asscaffoldparser = subAssemblyParsers.add_parser("scaffold",
                                                     parents=[p],
                                                     add_help=False,
                                                     help="Scaffold phased partitions with RagTag")
    asscaffoldparser.add_argument("-i", dest="phasingFile",
                                  required=True,
                                  help="Location of 'assembly phase' TSV file")
    asscaffoldparser.add_argument("-f", dest="fastaFiles",
                                  required=True,
                                  nargs="+",
                                  help="Location of one or more FASTA files of contigs given to 'assembly phase'")
    asscaffoldparser.add_argument("-r", dest="referenceFile",
                                  required=True,
                                  help="Location of reference genome FASTA file")
    asscaffoldparser.add_argument("-o", dest="outputDirectory",
                                  required=True,
                                  help="Location to write output files")
    asscaffoldparser.add_argument("--multiline", dest="lineLength",
                                  required=False,
                                  type=int,
                                  help="""Optionally, specify the number of characters per line
                                  in the output; default == 0 for no multilining""",
                                  default=0)
    asscaffoldparser.add_argument("--threads", dest="threads",
                                  required=False,
                                  type=int,
                                  help="""Optionally, specify the number of threads to use for
                                  RagTag and minimap2; default == 1""",
                                  default=1)
    asscaffoldparser.add_argument("--ragtag", dest="ragtag",
                                  required=False,
                                  help="""Optionally, specify the ragtag.py file
                                  if it is not discoverable in the path""",
                                  default=None)
    asscaffoldparser.add_argument("--minimap2", dest="minimap2",
                                  required=False,
                                  help="""Optionally, specify the minimap2 executable file
                                  if it is not discoverable in the path""",
                                  default=None)
    asscaffoldparser.add_argument("--paf2dotplot", dest="paf2dotplot",
                                  required=False,
                                  help="""Optionally, specify the paf2dotplot.r file if it is not
                                  discoverable in the path; if it cannot be found, dotplots
                                  of the scaffolded partitions will not be made""",
                                  default=None)
    asscaffoldparser.add_argument("--preset", dest="preset",
                                  required=False,
                                  choices=["asm5", "asm10", "asm20"],
                                  help="""Optionally, specify the minimap2 preset to use for
                                  dotplot alignments; default == 'asm20'""",
                                  default="asm20")
    asscaffoldparser.add_argument("--plotSize", dest="plotSize",
                                  required=False,
                                  type=int,
                                  help="""Optionally, specify the dotplot size in inches;
                                  default == 15""",
                                  default=15)
    asscaffoldparser.add_argument("--minRefLen", dest="minRefLen",
                                  required=False,
                                  type=int,
                                  help="""Optionally, specify the minimum reference sequence length
                                  to include in dotplots; default == 1000000""",
                                  default=1000000)
    asscaffoldparser.add_argument("--minQueryLen", dest="minQueryLen",
                                  required=False,
                                  type=int,
                                  help="""Optionally, specify the minimum query sequence length
                                  to include in dotplots; default == 400000""",
                                  default=400000)
    asscaffoldparser.add_argument("--minPlotAlignLen", dest="minPlotAlignLen",
                                  required=False,
                                  type=int,
                                  help="""Optionally, specify the minimum alignment length
                                  to include in dotplots; default == 10000""",
                                  default=10000)
    
    # Blast subparser
    bparser = subparsers.add_parser("blast",
                                    parents=[p],
                                    add_help=False,
                                    help="BLAST (/MMseqs2) handling")
    bparser.set_defaults(func=bmain)
    
    subBlastParsers = bparser.add_subparsers(dest="blastMode",
                                             required=True)
    
    # Blast > filter mode
    bfilterparser = subBlastParsers.add_parser("filter",
                                               parents=[p],
                                               add_help=False,
                                               help="Filter a sorted .outfmt6 file")
    bfilterparser.add_argument("-i", dest="outfmt6File",
                               required=True,
                               help="""Location of BLAST outfmt6-style file; file must be sorted
                               such that query results occur as a contiguous block, within which
                               results are sorted from most to least significant. This is default
                               behaviour for BLAST.""")
    bfilterparser.add_argument("-o", dest="outputFileName",
                               required=True,
                               help="Write filtered outfmt6-style file to this location")
    bfilterparser.add_argument("--maxhits", dest="maxhits",
                               required=False,
                               type=int,
                               help="Optionally filter to maximally this many hits per query",
                               default=None)
    bfilterparser.add_argument("--evalue", dest="evalue",
                               required=False,
                               type=float,
                               help="Optionally ignore hits with worse than this evalue",
                               default=None)
    bfilterparser.add_argument("--id", dest="identity",
                               required=False,
                               type=float,
                               help="""Optionally ignore hits with worse than this identity;
                               give values as a ratio from 0 to 1""",
                               default=None)
    
    # Blast > tx2gene mode
    btx2gparser = subBlastParsers.add_parser("tx2gene",
                                             parents=[p],
                                             add_help=False,
                                             help="Collapse BLAST results from transcript (mRNA) to gene-level")
    btx2gparser.add_argument("-i", dest="outfmt6File",
                             required=True,
                             help="""Location of BLAST outfmt6-style file; file must be sorted
                             such that query results occur as a contiguous block, within which
                             results are sorted from most to least significant. This is default
                             behaviour for BLAST.""")
    btx2gparser.add_argument("-g", dest="gff3File",
                             required=True,
                             help="Location of GFF3 enabling relation of mRNAs to their genes")
    btx2gparser.add_argument("-o", dest="outputFileName",
                             required=True,
                             help="Write modified outfmt6-style file to this location")
    
    # Blast > to subparser
    btoparser = subBlastParsers.add_parser("to",
                                           parents=[p],
                                           add_help=False,
                                           help="Blast results file conversion")
    btoparser.set_defaults(func=bmain)
    
    subBlastToParsers = btoparser.add_subparsers(dest="blastToMode",
                                                 required=True)
    
    # Blast > to > homologs mode
    btohparser = subBlastToParsers.add_parser("homologs",
                                              parents=[p],
                                              add_help=False,
                                              help="Blast to homologs TSV (reciprocal best) conversion")
    btohparser.add_argument("-i1", dest="inputFile1",
                            required=True,
                            help="Location of first outfmt6 file")
    btohparser.add_argument("-i2", dest="inputFile2",
                            required=True,
                            help="Location of second outfmt6 file")
    btohparser.add_argument("-o", dest="outputFileName",
                            required=True,
                            help="Output TSV (2 columns; queryid targetid) file name")
    btohparser.add_argument("--evalue", dest="evalue",
                            required=False,
                            type=float,
                            help="Optionally ignore hits with worse than this evalue",
                            default=None)
    
    # Cluster subparser
    cparser = subparsers.add_parser("cluster",
                                    parents=[p],
                                    add_help=False,
                                    help="Clustering result (CD-HIT/MMseqs2/BINge) handling")
    cparser.set_defaults(func=cmain)
    
    subClusterParsers = cparser.add_subparsers(dest="clusterMode",
                                               required=True)
    
    # Cluster > reformat mode
    creformatparser = subClusterParsers.add_parser("reformat",
                                                   parents=[p],
                                                   add_help=False,
                                                   help="Reformat and/or filter clustering predictions")
    creformatparser.add_argument("-i", dest="clusterFile",
                                 required=True,
                                 help="Location of any compatible clusterer's result file")
    creformatparser.add_argument("-if", dest="inputFileFormat",
                                 required=True,
                                 choices=["binge", "cdhit", "corset", "mmseqs", "pantools", "2columnleft", "2columnright"],
                                 help="""File format/program results being input; '2columnleft' means cluster IDs/keys
                                 are in the left column and member IDs in the right column""")
    creformatparser.add_argument("-o", dest="outputFileName",
                                 required=True,
                                 help="Write reformatted file to this location")
    creformatparser.add_argument("-of", dest="outputFileFormat",
                                 required=True,
                                 choices=["binge", "cdhit", "corset", "mmseqs", "pantools", "2columnleft", "2columnright"],
                                 help="""File format to write outputs to; note that certain formats e.g., 'binge' can only
                                 be produced if the input format was also 'binge'""")
    creformatparser.add_argument("--fasta", dest="fastaFiles",
                                 required=False,
                                 nargs="+",
                                 help="""Optionally, filter down to clusters that contain a
                                 sequence in one or more FASTA files""",
                                 default=[])
    creformatparser.add_argument("--list", dest="listFiles",
                                 required=False,
                                 nargs="+",
                                 help="""Optionally, filter down to clusters that contain a
                                 sequence listed in one or more 1-column text files""",
                                 default=[])
    
    # Domains subparser
    dparser = subparsers.add_parser("domains",
                                    parents=[p],
                                    add_help=False,
                                    help="Protein domain prediction handling")
    dparser.set_defaults(func=dmain)
    
    subDomainsParsers = dparser.add_subparsers(dest="domainsMode",
                                               required=True)
    
    # Domains > resolve mode
    dresolveparser = subDomainsParsers.add_parser("resolve",
                                                  parents=[p],
                                                  add_help=False,
                                                  help="Resolve overlapping domain predictions")
    dresolveparser.add_argument("-i", dest="domainsFile",
                                required=True,
                                help="Location of .domtblout or .domains.tsv file")
    dresolveparser.add_argument("-o", dest="outputFileName",
                                required=True,
                                help="Write parsed domtblout output to file")
    dresolveparser.add_argument("--evalue", dest="evalue",
                                required=False,
                                type=float,
                                help="Optionally ignore hits with worse than this evalue",
                                default=None)
    dresolveparser.add_argument("--overlapPercent", dest="overlapCutoff",
                                required=False,
                                type=float,
                                help="""Specify the percentage value (as a ratio from 0 to 1) under which
                                overlaps are handled by trimming, and over which overlaps are handled
                                by culling the domain with worse E-value; default == 0.25, equivalent
                                to 25 percent""",
                                default=0.25)
    dresolveparser.add_argument("--tsv", dest="isDomainsTsvFormat",
                                required=False,
                                action="store_true",
                                help="""Optionally, provide this flag if the input domains file
                                has already been parsed into a .domains.tsv format""",
                                default=False)
    
    # FASTA subparser
    fparser = subparsers.add_parser("fasta",
                                    parents=[p],
                                    add_help=False,
                                    help="FASTA file handling")
    fparser.set_defaults(func=fmain)
    
    subFASTAParsers = fparser.add_subparsers(dest="fastaMode",
                                             required=True)
    
    # FASTA > chunk mode
    fchunkparser = subFASTAParsers.add_parser("chunk",
                                              parents=[p],
                                              add_help=False,
                                              help="Split FASTA into chunks")
    fchunkparser.add_argument("-i", dest="fastaFile",
                              required=True,
                              help="Location of FASTA file")
    fchunkparser.add_argument("-o", dest="outputDirectory",
                              required=True,
                              help="Directory to write chunk files to")
    fchunkparser.add_argument("-by", dest="chunkBy",
                              required=True,
                              choices=["chunks", "sequences"],
                              help="""Specify whether -n indicates the number of output 'chunks'
                              (the number of sequences per chunk may vary), or the number of
                              'sequences' per chunk (the number of output chunks may vary)""")
    fchunkparser.add_argument("-n", dest="chunkValue",
                              required=True,
                              type=int,
                              help="""The number of chunks, or the number of sequences per
                              chunk, according to -by""")
    fchunkparser.add_argument("--naive", dest="isNaive",
                              required=False,
                              action="store_true",
                              help="""Optionally, with '-by sequences', write exactly -n sequences
                              per chunk such that the last chunk may be smaller; by default,
                              allocated chunking is used to balance the number of sequences
                              across chunks, which may result in fewer than -n sequences per chunk""",
                              default=False)
    fchunkparser.add_argument("--prefix", dest="prefix",
                              required=False,
                              help="""Optionally, specify the prefix for chunk file names, which
                              are numbered like '{prefix}1.fasta'; default == 'chunk'""",
                              default="chunk")
    fchunkparser.add_argument("--multiline", dest="lineLength",
                              required=False,
                              type=int,
                              help="""Optionally, specify the number of characters per line
                              in the output; default == 0 for no multilining""",
                              default=0)
    
    # FASTA > concat mode
    fconcatparser = subFASTAParsers.add_parser("concat",
                                               parents=[p],
                                               add_help=False,
                                               help="Concatenate FASTA files")
    fconcatparser.add_argument("-i", dest="inputLocations",
                               required=True,
                               nargs="+",
                               help="""Location of one or more FASTA files and/or directories
                               containing FASTA files to concatenate""")
    fconcatparser.add_argument("-o", dest="outputFileName",
                               required=True,
                               help="Location to write concatenated FASTA file")
    fconcatparser.add_argument("--minimum", dest="minimumLength",
                               required=False,
                               type=int,
                               help="""Optionally, specify the minimum length of a sequence to be
                               included in the output; default == 0 for no minimum""",
                               default=0)
    fconcatparser.add_argument("--multiline", dest="lineLength",
                               required=False,
                               type=int,
                               help="""Optionally, specify the number of characters per line
                               in the output; default == 0 for no multilining""",
                               default=0)
    fconcatparser.add_argument("--suffixes", dest="fileSuffixes",
                               required=False,
                               nargs="+",
                               help="""Optionally, specify one or more file endings to locate
                               FASTA files within -i directories (a further '.gz' ending is
                               tolerated); default == '.fasta' '.fas' '.fa' '.fna' '.faa'
                               '.aa' '.prot' '.nucl' '.trans' '.mrna'""",
                               default=[".fasta", ".fas", ".fa", ".fna", ".faa",
                                        ".aa", ".prot", ".nucl", ".trans", ".mrna"])
    
    # FASTA > explode mode
    fexplodeparser = subFASTAParsers.add_parser("explode",
                                                parents=[p],
                                                add_help=False,
                                                help="Explode FASTA into contigs")
    fexplodeparser.add_argument("-i", dest="fastaFile",
                                 required=True,
                                 help="Location of FASTA file")
    fexplodeparser.add_argument("-o", dest="outputDirectory",
                                 required=True,
                                 help="Directory to write contig files to")
    
    # FASTA > filter mode
    ffilterparser = subFASTAParsers.add_parser("filter",
                                               parents=[p],
                                               add_help=False,
                                               help="Filter FASTA sequences by length and/or ID")
    ffilterparser.add_argument("-i", dest="fastaFile",
                               required=True,
                               help="Location of FASTA file")
    ffilterparser.add_argument("-o", dest="outputFileName",
                               required=True,
                               help="Location to write filtered FASTA file")
    ffilterparser.add_argument("--minimum", dest="minimumLength",
                               required=False,
                               type=int,
                               help="""Optionally, specify the minimum length (inclusive) of a
                               sequence to be retained in the output""",
                               default=None)
    ffilterparser.add_argument("--maximum", dest="maximumLength",
                               required=False,
                               type=int,
                               help="""Optionally, specify the maximum length (inclusive) of a
                               sequence to be retained in the output""",
                               default=None)
    ffilterparser.add_argument("--include", dest="include",
                               required=False,
                               nargs="+",
                               help="""Optionally, specify one or more strings and/or files listing
                               strings; only sequences whose ID contains at least one of these
                               (case sensitive) will be retained in the output""",
                               default=[])
    ffilterparser.add_argument("--exclude", dest="exclude",
                               required=False,
                               nargs="+",
                               help="""Optionally, specify one or more strings and/or files listing
                               strings; sequences whose ID contains any of these (case sensitive)
                               will be removed from the output; takes precedence over --include""",
                               default=[])
    ffilterparser.add_argument("--descriptions", dest="asDescription",
                               required=False,
                               action="store_true",
                               help="""Optionally, search for --include and --exclude strings in the
                               full FASTA sequence header ('description') rather than just the ID
                               (which is everything up to the first whitespace)""",
                               default=False)
    ffilterparser.add_argument("--multiline", dest="lineLength",
                               required=False,
                               type=int,
                               help="""Optionally, specify the number of characters per line
                               in the output; default == 0 for no multilining""",
                               default=0)
    
    # FASTA > gaps mode
    fgapsparser = subFASTAParsers.add_parser("gaps",
                                             parents=[p],
                                             add_help=False,
                                             help="Encode gap regions as BED 3-column format")
    fgapsparser.add_argument("-i", dest="fastaFile",
                             required=True,
                             help="Location of FASTA file")
    fgapsparser.add_argument("-o", dest="outputFileName",
                             required=True,
                             help="Write gap region BED output to file")
    
    # FASTA > grabber mode
    fgrabberparser = subFASTAParsers.add_parser("grabber",
                                                parents=[p],
                                                add_help=False,
                                                help="Retrieve or remove sequences by ID")
    fgrabberparser.add_argument("-i", dest="fastaFiles",
                                required=True,
                                nargs="+",
                                help="Location of one or more FASTA files")
    fgrabberparser.add_argument("-s", dest="sequences",
                                required=True,
                                nargs="+",
                                help="""Specify one or more sequence IDs, files listing sequence IDs,
                                and/or two column TSVs of 'fasta_file' (an -i file name) and
                                'contig_id' values; values must exactly match a sequence's ID
                                (everything up to the first whitespace) or its full description""")
    fgrabberparser.add_argument("-o", dest="outputFileName",
                                required=True,
                                help="Location to write FASTA file")
    fgrabberparser.add_argument("--behaviour", "-b", dest="behaviour",
                                required=False,
                                choices=["retrieve", "remove"],
                                help="""Optionally, specify whether to 'retrieve' the -s sequences
                                (in the order given) or 'remove' them (retaining file order);
                                default == 'retrieve'""",
                                default="retrieve")
    
    # FASTA > ids mode
    flenparser = subFASTAParsers.add_parser("ids",
                                            parents=[p],
                                            add_help=False,
                                            help="Write sequence identifiers")
    flenparser.add_argument("-i", dest="fastaFile",
                            required=True,
                            help="Location of FASTA file")
    flenparser.add_argument("-o", dest="outputFileName",
                            required=True,
                            help="Location to write output")
    flenparser.add_argument("--descriptions", dest="asDescription",
                            required=False,
                            action="store_true",
                            help="""Optionally write the full FASTA sequence header
                            ('description') rather than just the ID (which is everything
                            up to the first whitespace)""",
                            default=False)
    
    # FASTA > lengths mode
    flenparser = subFASTAParsers.add_parser("lengths",
                                            parents=[p],
                                            add_help=False,
                                            help="Write sequence lengths as TSV or list")
    flenparser.add_argument("-i", dest="fastaFile",
                            required=True,
                            help="Location of FASTA file")
    flenparser.add_argument("-o", dest="outputFileName",
                            required=True,
                            help="Location to write output")
    flenparser.add_argument("--list", dest="asList",
                            required=False,
                            action="store_true",
                            help="""Optionally write output as a one-column text file
                            of just the sequence lengths, rather than the default
                            two-column TSV (seq ID : length)""",
                            default=False)
    
    # FASTA > rc mode
    frcparser = subFASTAParsers.add_parser("rc",
                                           parents=[p],
                                           add_help=False,
                                           help="Reverse complement FASTA sequence(s)")
    frcparser.add_argument("-i", dest="fastaFile",
                           required=True,
                           help="Location of FASTA file")
    frcparser.add_argument("-o", dest="outputFileName",
                           required=True,
                           help="Location to write modified FASTA file")
    frcparser.add_argument("--seqs", dest="sequences",
                           required=False,
                           nargs="+",
                           help="""Optionally, specify one or more sequence IDs to reverse complement and/or
                           one or more files listing sequence IDs. All unspecified contigs will be left as-is;
                           by default if you do not specify any arguments here,
                           ALL contigs will be reverse complemented""",
                           default=[])
    
    # FASTA > rename mode
    frenameparser = subFASTAParsers.add_parser("rename",
                                               parents=[p],
                                               add_help=False,
                                               help="Rename FASTA sequences")
    frenameparser.add_argument("-i", dest="fastaFile",
                               required=True,
                               help="Location of FASTA file")
    frenameparser.add_argument("-o", dest="outputFileName",
                               required=True,
                               help="Location to write modified FASTA file")
    frenameparser.add_argument("--sub", dest="substitution",
                               required=False,
                               nargs="+",
                               help="""Optionally provide one or more old:new (or old,new) pairs
                               through the command-line, OR a TSV file with old\tnew format.
                               Enacts a simple sed-like string substitution that is applied
                               BEFORE --format is interpreted""",
                               default=[])
    frenameparser.add_argument("--format", dest="formatString",
                               required=False,
                               help="""Format string to use with renaming; {i} for
                               an iterating integer; {seqid} for the original ID""",
                               default="")
    
    # FASTA > setops mode
    fsetopsparser = subFASTAParsers.add_parser("setops",
                                               parents=[p],
                                               add_help=False,
                                               help="Perform set operations on sequence IDs of two FASTA files")
    fsetopsparser.add_argument("-i", dest="fastaFile",
                               required=True,
                               help="Location of first FASTA file")
    fsetopsparser.add_argument("-i2", dest="fastaFile2",
                               required=True,
                               help="Location of second FASTA file")
    fsetopsparser.add_argument("-s", dest="setOperation",
                               required=True,
                               choices=["union", "intersection", "difference"],
                               help="""Specify the set operation to perform; 'difference' gives
                               the sequence IDs in -i that are not in -i2""")
    fsetopsparser.add_argument("-o", dest="outputFileName",
                               required=True,
                               help="Location to write list of sequence IDs")
    
    # FASTA > slice mode
    fsliceparser = subFASTAParsers.add_parser("slice",
                                              parents=[p],
                                              add_help=False,
                                              help="Slice region(s) from FASTA contig(s)")
    fsliceparser.add_argument("-i", dest="fastaFile",
                              required=True,
                              help="Location of FASTA file")
    fsliceparser.add_argument("-s", dest="slices",
                              required=True,
                              nargs="+",
                              help="""One or more slices in contig:start-end format; give coordinates
                              in 1-based and inclusive layout akin to GFF3""")
    fsliceparser.add_argument("-o", dest="outputFileName",
                              required=True,
                              help="Write FASTA slices to file")
    
    # FASTA > softmask mode
    fsoftmaskparser = subFASTAParsers.add_parser("softmask",
                                                 parents=[p],
                                                 add_help=False,
                                                 help="Encode softmasked regions as BED 3-column format")
    fsoftmaskparser.add_argument("-i", dest="fastaFile",
                                 required=True,
                                 help="Location of FASTA file")
    fsoftmaskparser.add_argument("-o", dest="outputFileName",
                                 required=True,
                                 help="Write softmasked region BED output to file")
    
    # FASTA > stats mode
    fstatsparser = subFASTAParsers.add_parser("stats",
                                             parents=[p],
                                             add_help=False,
                                             help="Report FASTA statistics")
    fstatsparser.add_argument("-i", dest="fastaFile",
                              required=True,
                              help="Location of FASTA file")
    fstatsparser.add_argument("--out", "-o", dest="outputFileName",
                              required=False,
                              help="Optionally, write statistics output to file")
    
    # FASTA > to subparser
    ftoparser = subFASTAParsers.add_parser("to",
                                           parents=[p],
                                           add_help=False,
                                           help="FASTA conversion")
    ftoparser.set_defaults(func=fmain)
    
    subFASTAToParsers = ftoparser.add_subparsers(dest="fastaToMode",
                                                 required=True)
    
    # FASTA > to > fasta mode
    ftofparser = subFASTAToParsers.add_parser("fasta",
                                              parents=[p],
                                              add_help=False,
                                              help="FASTA to FASTA re-formatter")
    ftofparser.add_argument("-i", dest="fastaFile",
                            required=True,
                            help="Location of FASTA file")
    ftofparser.add_argument("-o", dest="outputFileName",
                            required=True,
                            help="Location to write re-formatted FASTA file")
    ftofparser.add_argument("--seqstrip", dest="seqStrip",
                            required=False,
                            nargs="+",
                            help="""Optionally, specify one or more strings to remove from
                            sequences (not IDs) e.g., '-' to convert an MSA back to unaligned
                            FASTA; case sensitive""",
                            default=[])
    ftofparser.add_argument("--multiline", dest="lineLength",
                            required=False,
                            type=int,
                            help="""Optionally, specify the number of characters per line
                            in the output; default == 0 for no multilining""",
                            default=0)
    
    # FASTA > to > msa mode
    ftomsaparser = subFASTAToParsers.add_parser("msa",
                                                parents=[p],
                                                add_help=False,
                                                help="FASTA to MSA with MAFFT")
    ftomsaparser.add_argument("-i", dest="fastaFile",
                              required=True,
                              help="Location of FASTA file")
    ftomsaparser.add_argument("-o", dest="outputFileName",
                              required=True,
                              help="Location to write MSA FASTA file")
    ftomsaparser.add_argument("--mafft", dest="mafft",
                              required=False,
                              help="""Optionally, specify the mafft executable file
                              if it is not discoverable in the path""",
                              default=None)
    ftomsaparser.add_argument("--alg", dest="algorithm",
                              required=False,
                              choices=["auto", "einsi", "linsi", "ginsi", "fftns1", "fftns2", "fftnsi"],
                              help="""Optionally, specify the MAFFT algorithm to use for alignment;
                              default == 'auto'""",
                              default="auto")
    ftomsaparser.add_argument("--maxiterate", dest="maxiterate",
                              required=False,
                              type=int,
                              help="""Optionally, specify the --maxiterate value to use for alignment;
                              this is ignored by '--alg auto'; default == 0""",
                              default=0)
    ftomsaparser.add_argument("--threads", dest="threads",
                              required=False,
                              type=int,
                              help="""Optionally, specify the number of threads to use for alignment;
                              default == 1""",
                              default=1)
    ftomsaparser.add_argument("--codons", dest="asCodons",
                              required=False,
                              action="store_true",
                              help="""Optionally, provide this flag to align nucleotide sequences
                              by codon; sequences are translated in the +ve strand and frame 0,
                              so they should be CDS' that match this assumption""",
                              default=False)
    
    # GFF3 subparser
    gparser = subparsers.add_parser("gff3",
                                    parents=[p],
                                    add_help=False,
                                    help="GFF3 file handling")
    gparser.set_defaults(func=gmain)
    
    subGFF3Parsers = gparser.add_subparsers(dest="gff3Mode",
                                            required=True)
    
    # GFF3 > annotate mode
    gannotateparser = subGFF3Parsers.add_parser("annotate",
                                                parents=[p],
                                                add_help=False,
                                                help="Annotate attributes into a GFF3 file")
    gannotateparser.add_argument("-i", dest="gff3File",
                                 required=True,
                                 help="Location of GFF3 file")
    gannotateparser.add_argument("-t", dest="tableFile",
                                 required=True,
                                 help="Location of table file")
    gannotateparser.add_argument("-c", dest="columnAttributeDelimiter",
                                 required=True,
                                 nargs="+",
                                 help="""Specify one or more 'tableColumn:attributeKey:delimiter' trios, where
                                 the -t column will be mapped as a GFF3 attribute with 'attributeKey=value'
                                 format. The delimiter will determine whether multiple values exist in the table
                                 column and to only return the first, or if you leave it blank like
                                 'gene_name:Name:' then no splitting will occur and the entire tableColumn
                                 value will be used as-is.""")
    gannotateparser.add_argument("-o", dest="outputFileName",
                                 required=True,
                                 help="Location to write modified GFF3 output")
    
    # GFF3 > filter mode
    gfilterparser = subGFF3Parsers.add_parser("filter",
                                              parents=[p],
                                              add_help=False,
                                              help="Filter GFF3 file")
    gfilterparser.add_argument("-i", dest="gff3File",
                               required=True,
                               help="Location of GFF3 file")
    gfilterparser.add_argument("-r", dest="retrieveOrRemove",
                               required=True,
                               choices=["retrieve", "remove"],
                               help="Specify whether selected regions are retrieved or removed")
    gfilterparser.add_argument("-o", dest="outputFileName",
                               required=True,
                               help="Location to write filtered GFF3 output")
    gfilterparser.add_argument("--regions", dest="regions",
                               required=False,
                               nargs="+",
                               help="""Optionally, specify one or more regions to select with
                               contig:start-end format (e.g., 'chr1:1000000-2000000') or just
                               with the contig alone""",
                               default=[])
    gfilterparser.add_argument("--list", dest="listFile",
                               required=False,
                               help="Optional location of a 1-column text file to parse for listed values",
                               default=None)
    gfilterparser.add_argument("--values", dest="values",
                               required=False,
                               nargs="+",
                               help="Optionally, specify one or more values to select",
                               default=[])
    
    # GFF3 > merge mode
    gmergeparser = subGFF3Parsers.add_parser("merge",
                                             parents=[p],
                                             add_help=False,
                                             help="Merge GFF3 files")
    gmergeparser.add_argument("-i", dest="gff3File",
                              required=True,
                              help="Location of first GFF3 file")
    gmergeparser.add_argument("-2", dest="gff3File2",
                              required=True,
                              help="Location of second GFF3 file to merge into the first file")
    gmergeparser.add_argument("-o", dest="outputFileName",
                              required=True,
                              help="Location to write merged GFF3 output")
    gmergeparser.add_argument("--outputDetails", dest="outputDetailsName",
                              required=False,
                              help="Optional location to write merging details",
                              default=None)
    gmergeparser.add_argument("--isoformPercent", dest="isoformPercent",
                              required=False,
                              type=float,
                              help="""Specify the percentage overlap of two models before they are clustered
                              as isoforms; default == 0.3, equivalent to 30 percent.""",
                              default=0.3)
    gmergeparser.add_argument("--duplicatePercent", dest="duplicatePercent",
                              required=False,
                              type=float,
                              help="""Specify the percentage overlap of two models before they are considered
                              as duplicates; duplicates will not be merged from file 2 into file 1;
                              default == 0.6, equivalent to 60 percent.""",
                              default=0.6)
    
    # GFF3 > pcr mode
    gpcrparser = subGFF3Parsers.add_parser("pcr",
                                           parents=[p],
                                           add_help=False,
                                           help="Extract gene model fragments for e.g., PCR primer design")
    gpcrparser.add_argument("-i", dest="gff3File",
                            required=True,
                            help="Location of GFF3 file")
    gpcrparser.add_argument("-f", dest="fastaFile",
                            required=True,
                            help="Location of FASTA (e.g., genome) file")
    gpcrparser.add_argument("-m", dest="modelIdentifier",
                            required=True,
                            help="Identifier for GFF3 feature to model")
    gpcrparser.add_argument("-o", dest="outputFileName",
                            required=True,
                            help="Location to write model output")
    gpcrparser.add_argument("--buffer", dest="buffer",
                            required=False,
                            type=int,
                            help="Optionally obtain the provided length of surrounding sequence")
    
    # GFF3 > rc mode
    grcparser = subGFF3Parsers.add_parser("rc",
                                          parents=[p],
                                          add_help=False,
                                          help="Reverse complement GFF3 annotation(s)")
    grcparser.add_argument("-i", dest="gff3File",
                           required=True,
                           help="Location of GFF3 file")
    grcparser.add_argument("-f", dest="fastaFile",
                           required=True,
                           help="Location of FASTA (e.g., genome) file")
    grcparser.add_argument("-o", dest="outputFileName",
                           required=True,
                           help="Location to write modified FASTA file")
    grcparser.add_argument("--seqs", dest="sequences",
                           required=False,
                           nargs="+",
                           help="""Optionally, specify one or more contig IDs to reverse complement annotations and/or
                           one or more files listing contig IDs. All unspecified contigs will be left as-is;
                           by default if you do not specify any arguments here, annotations on
                           ALL contigs will be reverse complemented""",
                           default=[])
    
    # GFF3 > relabel mode
    grelabelparser = subGFF3Parsers.add_parser("relabel",
                                           parents=[p],
                                           add_help=False,
                                           help="Relabel parts of a GFF3 file")
    grelabelparser.add_argument("-i", dest="gff3File",
                                required=True,
                                help="Location of GFF3 file")
    grelabelparser.add_argument("-o", dest="outputFileName",
                                required=True,
                                help="Location to write modified GFF3")
    grelabelparser.add_argument("--list", dest="listFile",
                                required=False,
                                help="""Optionally, specify the location of a 2-column headerless
                                list with oldid:newid values for naive in-place line replacement""")
    grelabelparser.add_argument("--csuffix", dest="contigSuffix",
                                required=False,
                                help="""Optionally, specify a suffix to add to every contig e.g.,
                                if you have renamed the underlying genomic sequences""")
    grelabelparser.add_argument("--gsuffix", dest="geneSuffix",
                                required=False,
                                help="""Optionally, specify a suffix to add to every gene e.g.,
                                if you want to merge haplotype-resolved annotations together""")
    
    # GFF3 > sort mode
    gsortparser = subGFF3Parsers.add_parser("sort",
                                            parents=[p],
                                            add_help=False,
                                            help="Sort GFF3 in simple hierarchical order")
    gsortparser.add_argument("-i", dest="gff3File",
                             required=True,
                             help="Location of GFF3 file")
    gsortparser.add_argument("-o", dest="outputFileName",
                             required=True,
                             help="Location to write sorted GFF3 output")
    
    # GFF3 > stats mode
    gstatsparser = subGFF3Parsers.add_parser("stats",
                                             parents=[p],
                                             add_help=False,
                                             help="Report GFF3 statistics")
    gstatsparser.add_argument("-i", dest="gff3File",
                              required=True,
                              help="Location of GFF3 file")
    gstatsparser.add_argument("-o", dest="outputFileName",
                              required=True,
                              help="Location to write statistics output")
    
    # GFF3 > miniprot subparser
    gff3mpparser = subGFF3Parsers.add_parser("miniprot",
                                             parents=[p],
                                             add_help=False,
                                             help="Miniprot GFF3 handling")
    gff3mpparser.set_defaults(func=gmain)
    
    subGFF3MpParsers = gff3mpparser.add_subparsers(dest="gff3MiniprotMode",
                                                   required=True)
    
    # GFF3 > miniprot > reformat mode
    gmpreformatparser = subGFF3MpParsers.add_parser("reformat",
                                                    parents=[p],
                                                    add_help=False,
                                                    help="Add gene and exon features")
    gmpreformatparser.add_argument("-i", dest="gff3File",
                                   required=True,
                                   help="Location of miniprot GFF3 file")
    gmpreformatparser.add_argument("-o", dest="outputFileName",
                                   required=True,
                                   help="Location to write reformatted miniprot GFF3 file")
    
    # GFF3 > miniprot > resolve mode
    gmpresolveparser = subGFF3MpParsers.add_parser("resolve",
                                             parents=[p],
                                             add_help=False,
                                             help="Resolve overlapping miniprot annotations; also reformats")
    gmpresolveparser.add_argument("-i", dest="gff3File",
                                  required=True,
                                  help="Location of miniprot GFF3 file")
    gmpresolveparser.add_argument("-o", dest="outputFileName",
                                  required=True,
                                  help="Location to write overlap-resolved miniprot GFF3 file")
    
    # GFF3 > to subparser
    gff3toparser = subGFF3Parsers.add_parser("to",
                                             parents=[p],
                                             add_help=False,
                                             help="GFF3 conversion")
    gff3toparser.set_defaults(func=gmain)
    
    subGFF3ToParsers = gff3toparser.add_subparsers(dest="gff3ToMode",
                                                   required=True)
    
    # GFF3 > to > fasta mode
    gtofparser = subGFF3ToParsers.add_parser("fasta",
                                             parents=[p],
                                             add_help=False,
                                             help="GFF3 to FASTA conversion")
    gtofparser.add_argument("-i", dest="gff3File",
                            required=True,
                            help="Location of GFF3 file")
    gtofparser.add_argument("-f", dest="fastaFile",
                            required=True,
                            help="Location of FASTA (e.g., genome) file")
    gtofparser.add_argument("-o", dest="outputFilePrefix",
                            required=True,
                            help="Prefix to output files (suffixes will be set by output type)")
    gtofparser.add_argument("--features", dest="features",
                            required=False,
                            nargs="+",
                            help="""Specify one or more top level feature types to output sequences for;
                            child features with exons will be found, and if multiple exist only the
                            longest will be output. Hence, specifying 'gene' will output representative
                            mRNAs, whereas specifying 'mRNA' will output each isoform. Default ==
                            'mRNA'""",
                            default=["mRNA"])
    gtofparser.add_argument("--types", dest="types",
                            required=False,
                            nargs="+",
                            choices=["exon", "cds", "protein", "all"],
                            help="""Specify one or more types of sequence to output; each type will
                            be output into separate files, and only features which have all
                            available types will be emitted e.g., exon-only features will be
                            skipped if any other types are requested. Default == 'all' which 
                            is a shortcut to set the three other types.""",
                            default=["all"])
    gtofparser.add_argument("--translation", dest="translationTable",
                            required=False,
                            type=int,
                            help="""Specify the NCBI numeric genetic code to utilise for CDS
                            translation (if relevant); this should be an integer from 1 to 31
                            (default == 1 i.e., Standard Code)""",
                            default=1)
    
    # GFF3 > to > TSV mode
    gtotsvparser = subGFF3ToParsers.add_parser("tsv",
                                               parents=[p],
                                               add_help=False,
                                               help="GFF3 to TSV conversion")
    gtotsvparser.add_argument("-i", dest="gff3File",
                              required=True,
                              help="Location of GFF3 file")
    gtotsvparser.add_argument("-o", dest="outputFileName",
                              required=True,
                              help="Location to write TSV output")
    gtotsvparser.add_argument("-forEach", dest="forEach",
                              required=True,
                              help="""The value here should relate to any feature type in column 3 of
                              the GFF3; examples include 'gene' or 'mRNA'.""")
    gtotsvparser.add_argument("-map", dest="map",
                              required=True,
                              help="""A valid key that will be the left-most column and serve as a unique
                              value to anchor other details""")
    gtotsvparser.add_argument("-to", dest="to",
                              required=True,
                              nargs="+",
                              help="""One or more valid keys separated with a space; each key should correspond
                              to a GFF3 column or attribute value, and output columns will be based on the order
                              provided herein""")
    gtotsvparser.add_argument("--noHeader", dest="noHeader",
                              required=False,
                              action="store_true",
                              help="Set this flag to omit the header row",
                              default=False)
    gtotsvparser.add_argument("--null", dest="nullChar",
                              required=False,
                              help="""Optionally, specify the character(s) used to denote a lack of 'map' value;
                              default = '_'""",
                              default="_")
    gtotsvparser.add_argument("--sep", dest="sepChar",
                              required=False,
                              help="""Optionally, specify the character(s) used to separate multiple values of
                              the same 'map' key; default = ';'""",
                              default=";")
    
    # GFF3 > to > GFF3 mode
    gtogff3parser = subGFF3ToParsers.add_parser("gff3",
                                                parents=[p],
                                                add_help=False,
                                                help="GFF3 to GFF3 reformatting")
    gtogff3parser.add_argument("-i", dest="gff3File",
                               required=True,
                               help="Location of GFF3 file")
    gtogff3parser.add_argument("-o", dest="outputFileName",
                               required=True,
                               help="Location to write GFF3 output")
    
    # Homologs subparser
    hparser = subparsers.add_parser("homologs",
                                    parents=[p],
                                    add_help=False,
                                    help="Homologs TSV file handling")
    hparser.set_defaults(func=pmain)
    
    subHomologsParsers = hparser.add_subparsers(dest="homologsMode",
                                            required=True)
    
    # Homologs > annotate mode
    hannotateparser = subHomologsParsers.add_parser("annotate",
                                             parents=[p],
                                             add_help=False,
                                             help="Annotate a homologs file with GFF3 details")
    hannotateparser.add_argument("-i", dest="homologsFile",
                                 required=True,
                                 help="Location of homologs file")
    hannotateparser.add_argument("-g1", dest="gff3File1",
                                 required=True,
                                 help="Location of GFF3 file (first column of homologs)")
    hannotateparser.add_argument("-g2", dest="gff3File2",
                                 required=True,
                                 help="Location of GFF3 file (second column of homologs)")
    hannotateparser.add_argument("-o", dest="outputFileName",
                                 required=True,
                                 help="Location to write statistics output")
    
    # Homologs > to subparser
    homologstoparser = subHomologsParsers.add_parser("to",
                                                     parents=[p],
                                                     add_help=False,
                                                     help="Homologs conversion")
    homologstoparser.set_defaults(func=pmain)
    
    subHomologsToParsers = homologstoparser.add_subparsers(dest="homologsToMode",
                                                           required=True)
    
    # Homologs > to > BEDPE mode
    htobedpeparser = subHomologsToParsers.add_parser("bedpe",
                                             parents=[p],
                                             add_help=False,
                                             help="Homologs to BEDPE conversion")
    htobedpeparser.add_argument("-i", dest="homologsFile",
                                required=True,
                                help="Location of homologs file")
    htobedpeparser.add_argument("-g1", dest="gff3File1",
                                required=True,
                                help="Location of GFF3 file (first column of homologs)")
    htobedpeparser.add_argument("-g2", dest="gff3File2",
                                required=True,
                                help="Location of GFF3 file (second column of homologs)")
    htobedpeparser.add_argument("-o", dest="outputFileName",
                                required=True,
                                help="Location to write BEDPE output")
    
    # IRF mode
    irfparser = subparsers.add_parser("irf",
                                      parents=[p],
                                      add_help=False,
                                      help="Reformat IRF to GFF3")
    irfparser.set_defaults(func=irfmain)
    irfparser.add_argument("-i", dest="irfDatFile",
                           required=True,
                           help="Location of IRF .dat file")
    irfparser.add_argument("-o", dest="outputFileName",
                           required=True,
                           help="Location to write GFF3 output")
    irfparser.add_argument("--minLen", dest="minimumLength",
                           required=False,
                           type=int,
                           help="Optionally filter IRs < this length; set to 0 or -1 for no filtering",
                           default=0)
    irfparser.add_argument("--maxLen", dest="maximumLength",
                           required=False,
                           type=int,
                           help="Optionally filter IRs > this length; set to 0 or -1 for no filtering",
                           default=0)
    irfparser.add_argument("--minGap", dest="minimumGap",
                           required=False,
                           type=int,
                           help="Optionally filter IRs < this length; set to 0 or -1 for no filtering",
                           default=0)
    irfparser.add_argument("--maxGap", dest="maximumGap",
                           required=False,
                           type=int,
                           help="Optionally filter IRs > this length; set to 0 or -1 for no filtering",
                           default=0)
    irfparser.add_argument("--identity", dest="identityCutoff",
                           required=False,
                           type=float,
                           help="""Optionally filter IRs < this percentage identity (0-100); 
                           set to 0 for no filtering""",
                           default=0)
    
    # QC subparser
    qcparser = subparsers.add_parser("qc",
                                     parents=[p],
                                     add_help=False,
                                     help="Genome quality control handling")
    qcparser.set_defaults(func=qcmain)
    
    subQCParsers = qcparser.add_subparsers(dest="qcMode",
                                           required=True)
    
    # QC > compleasm subparser
    qccompleasmparser = subQCParsers.add_parser("compleasm",
                                                parents=[p],
                                                add_help=False,
                                                help="compleasm results handling")
    
    subQCCompleasmParsers = qccompleasmparser.add_subparsers(dest="compleasmMode",
                                                             required=True)
    
    # QC > compleasm > set_optimise mode
    qccsetoptparser = subQCCompleasmParsers.add_parser("set_optimise",
                                                       parents=[p],
                                                       add_help=False,
                                                       help="""Shuffle homologous contigs between
                                                       haplotype sets to optimise completeness""")
    qccsetoptparser.add_argument("-i", dest="runDirectories",
                                 required=True,
                                 nargs="+",
                                 help="Location of one or more compleasm output directories, one per haplotype")
    qccsetoptparser.add_argument("-f", dest="fastaFiles",
                                 required=True,
                                 nargs="+",
                                 help="""Location of the FASTA files compleasm was run on, in the
                                 same order as -i; homologous contigs must share an ID across files""")
    qccsetoptparser.add_argument("-o", dest="outputDirectory",
                                 required=True,
                                 help="Location to write one 'fasta grabber'-compatible TSV per haplotype set")
    qccsetoptparser.add_argument("--restarts", dest="restarts",
                                 required=False,
                                 type=int,
                                 help="""Optionally, specify the number of random restarts to
                                 optimise from; default == 30""",
                                 default=30)
    
    # QC > compleasm > tabulate mode
    qcctabulateparser = subQCCompleasmParsers.add_parser("tabulate",
                                                         parents=[p],
                                                         add_help=False,
                                                         help="Tabulate compleasm summary statistics")
    qcctabulateparser.add_argument("-i", dest="inputDirectories",
                                   required=True,
                                   nargs="+",
                                   help="""Location of one or more compleasm output directories
                                   and/or directories containing them""")
    qcctabulateparser.add_argument("-o", dest="outputFileName",
                                   required=True,
                                   help="Location to write summary table")
    
    # QC > fasta subparser
    qcfastaparser = subQCParsers.add_parser("fasta",
                                            parents=[p],
                                            add_help=False,
                                            help="FASTA statistics handling")
    
    subQCFastaParsers = qcfastaparser.add_subparsers(dest="qcFastaMode",
                                                     required=True)
    
    # QC > fasta > tabulate mode
    qcfatabulateparser = subQCFastaParsers.add_parser("tabulate",
                                                      parents=[p],
                                                      add_help=False,
                                                      help="Tabulate 'fasta stats' output files")
    qcfatabulateparser.add_argument("-i", dest="inputDirectories",
                                    required=True,
                                    nargs="+",
                                    help="""Location of one or more directories to search (recursively)
                                    for 'fasta stats' output files""")
    qcfatabulateparser.add_argument("-o", dest="outputFileName",
                                    required=True,
                                    help="Location to write statistics table")
    qcfatabulateparser.add_argument("--suffix", dest="suffix",
                                    required=False,
                                    help="""Optionally, specify the file suffix that identifies
                                    'fasta stats' output files; default == '.stats.tsv'""",
                                    default=".stats.tsv")
    qcfatabulateparser.add_argument("--depth", dest="maxDepth",
                                    required=False,
                                    type=int,
                                    help="""Optionally, specify how many directory levels to search,
                                    where 1 searches only the -i directories themselves; default == 0
                                    for no limit""",
                                    default=0)
    
    # QC > fastqc subparser
    qcfastqcparser = subQCParsers.add_parser("fastqc",
                                             parents=[p],
                                             add_help=False,
                                             help="FastQC results handling")
    
    subQCFastQCParsers = qcfastqcparser.add_subparsers(dest="fastqcMode",
                                                       required=True)
    
    # QC > fastqc > tabulate mode
    qcftabulateparser = subQCFastQCParsers.add_parser("tabulate",
                                                      parents=[p],
                                                      add_help=False,
                                                      help="Tabulate FastQC flags into an Excel workbook")
    qcftabulateparser.add_argument("-i", dest="inputDirectories",
                                   required=True,
                                   nargs="+",
                                   help="""Location of one or more FastQC output directories (one per
                                   read prefix, holding its '_fastqc.zip' file(s)) and/or directories
                                   containing them""")
    qcftabulateparser.add_argument("-o", dest="outputFileName",
                                   required=True,
                                   help="Location to write Excel (.xlsx) workbook")
    qcftabulateparser.add_argument("-s", dest="sampleNamesFile",
                                   required=False,
                                   help="""Optionally, specify a two column TSV of read prefixes
                                   (i.e., -i directory names) and sample names to label the first
                                   sheet with; every read prefix must be listed""",
                                   default=None)
    
    # RepeatMasker subparser
    rmparser = subparsers.add_parser("repeatmasker",
                                     parents=[p],
                                     add_help=False,
                                     help="RepeatMasker results handling")
    rmparser.set_defaults(func=rmmain)
    
    subRepeatMaskerParsers = rmparser.add_subparsers(dest="repeatmaskerMode",
                                                     required=True)
    
    # RepeatMasker > classify mode
    rmclassifyparser = subRepeatMaskerParsers.add_parser("classify",
                                                         parents=[p],
                                                         add_help=False,
                                                         help="Replace class/family labels in a .out file")
    rmclassifyparser.add_argument("-i", dest="outFile",
                                  required=True,
                                  help="Location of RepeatMasker .out file")
    rmclassifyparser.add_argument("-t", dest="classFamilyFile",
                                  required=True,
                                  help="""Location of two column TSV pairing repeat IDs
                                  (column 1) to class/family labels (column 2)""")
    rmclassifyparser.add_argument("-o", dest="outputFileName",
                                  required=True,
                                  help="Location to write relabelled .out file")
    rmclassifyparser.add_argument("--allowMissing", dest="allowMissing",
                                  required=False,
                                  action="store_true",
                                  help="""Optionally, leave the class/family of repeat IDs
                                  absent from the TSV unchanged; default == error if any
                                  repeat ID is absent""",
                                  default=False)
    
    # RNAmmer mode
    rnammerparser = subparsers.add_parser("rnammer",
                                          parents=[p],
                                          add_help=False,
                                          help="Reformat RNAmmer to GFF3")
    rnammerparser.set_defaults(func=rnammermain)
    rnammerparser.add_argument("-i", dest="rnammerGff2",
                               required=True,
                               help="Location of RNAmmer GFF2 file")
    rnammerparser.add_argument("-o", dest="outputFileName",
                               required=True,
                               help="Location to write GFF3 output")
    
    args = subParentParser.parse_args()
    
    # Split into mode-specific functions
    if args.mode == "apollo":
        print("## annotarium.py - Apollo file handling ##")
        validate_ap(args)
        apmain(args)
    if args.mode == "annotable":
        print("## annotarium.py - Annotation table handling ##")
        validate_at(args)
        atmain(args)
    if args.mode == "assembly":
        print("## annotarium.py - Genome assembly handling ##")
        validate_as(args)
        asmain(args)
    if args.mode == "blast":
        print("## annotarium.py - BLAST handling ##")
        validate_b(args)
        bmain(args)
    if args.mode == "cluster":
        print("## annotarium.py - Cluster handling ##")
        validate_c(args)
        cmain(args)
    if args.mode == "domains":
        print("## annotarium.py - Domain prediction handling ##")
        validate_d(args)
        dmain(args)
    if args.mode == "fasta":
        print("## annotarium.py - FASTA handling ##")
        validate_f(args)
        fmain(args)
    if args.mode == "gff3":
        print("## annotarium.py - GFF3 handling ##")
        validate_g(args)
        gmain(args)
    if args.mode == "irf":
        print("## annotarium.py - IRF results handling ##")
        validate_irf(args)
        irfmain(args)
    if args.mode == "homologs":
        print("## annotarium.py - Homologs (2 column IDs pair) handling ##")
        validate_p(args)
        pmain(args)
    if args.mode == "qc":
        print("## annotarium.py - Genome quality control handling ##")
        validate_qc(args)
        qcmain(args)
    if args.mode == "repeatmasker":
        print("## annotarium.py - RepeatMasker results handling ##")
        validate_rm(args)
        rmmain(args)
    if args.mode == "rnammer":
        print("## annotarium.py - RNAmmer handling ##")
        validate_rnammer(args)
        rnammermain(args)
    
    # Print completion flag if we reach this point
    print("Program completed successfully!")

def apmain(args):
    # Split into sub-mode-specific functions
    if args.apolloMode == "rename":
        print("## Apollo annotation renaming ##")
        raise NotImplementedError("'apollo rename' not yet functional, sorry!")
        #validate_ap_rename(args)
        #apollo_rename(args)
    if args.apolloMode == "update":
        print("## Genome annotation from apollo artifacts ##")
        raise NotImplementedError("'apollo update' not yet functional, sorry!")
        #validate_ap_update(args)
        #apollo_update(args)
    if args.apolloMode == "pipeline":
        print("## Integrate apollo annotations into existing GFF3 ##")
        raise NotImplementedError("'apollo pipeline' not yet functional, sorry!")
        #validate_ap_pipeline(args)
        #apollo_pipeline(args)

def atmain(args):
    # Split into sub-mode-specific functions
    if args.annotableMode == "filter":
        print("## Annotable filtering ##")
        validate_at_filter(args) # sets args.include, args.exclude and args.columns as lists
        annotable_filter(args)
    if args.annotableMode == "goseq":
        print("## Annotable GO term extraction ##")
        validate_at_goseq(args)
        annotable_goseq(args)
    if args.annotableMode == "ids":
        print("## Annotable identifiers ##")
        validate_at_ids(args)
        annotable_ids(args)
    if args.annotableMode == "tx2gene":
        print("## Annotable transcript -> gene collapse ##")
        validate_at_tx2gene(args)
        annotable_tx2gene(args)

def asmain(args):
    # Split into sub-mode-specific functions
    if args.assemblyMode == "homology_pair":
        print("## Assembly homologous contig pairing ##")
        validate_as_homology_pair(args) # sets args.matches
        assembly_homology_pair(args)
    if args.assemblyMode == "phase":
        print("## Assembly contig phasing ##")
        validate_as_phase(args)
        assembly_phase(args)
    if args.assemblyMode == "scaffold":
        print("## Assembly partition scaffolding ##")
        validate_as_scaffold(args) # sets args.partitions and args.partitionPaths
        assembly_scaffold(args)

def bmain(args):
    # Split into sub-mode-specific functions
    if args.blastMode == "filter":
        print("## Blast results filtration ##")
        validate_b_filter(args)
        blast_filter(args)
    if args.blastMode == "tx2gene":
        print("## Blast transcript -> gene collapse ##")
        validate_b_tx2gene(args)
        blast_tx2gene(args)
    if args.blastMode == "to":
        validate_b_to(args)
        if args.blastToMode == "homologs":
            print("## Blast to homologs (reciprocal best 2 column) conversion ##")
            validate_b_to_homologs(args)
            blast_to_homologs(args)
    
    print("BLAST handling complete!")

def cmain(args):
    # Split into sub-mode-specific functions
    if args.clusterMode == "reformat":
        print("## Clustering results reformatting ##")
        validate_c_reformat(args)
        cluster_reformat(args)
    
    print("Cluster handling complete!")

def dmain(args):
    # Split into sub-mode-specific functions
    if args.domainsMode == "resolve":
        print("## Domain overlap resolution ##")
        validate_d_resolve(args)
        domains_resolve(args)
    
    print("Domain handling complete!")

def fmain(args):
    # Split into sub-mode-specific functions
    if args.fastaMode == "chunk":
        print("## FASTA chunking ##")
        validate_f_chunk(args) # sets args.chunkPoints and args.outputFileNames
        fasta_chunk(args)
    if args.fastaMode == "concat":
        print("## FASTA concatenation ##")
        validate_f_concat(args) # sets args.fastaFiles as a list of files to concatenate
        fasta_concat(args)
    if args.fastaMode == "explode":
        print("## FASTA explosion ##")
        validate_f_explode(args)
        fasta_explode(args)
    if args.fastaMode == "filter":
        print("## FASTA filtering ##")
        validate_f_filter(args) # sets args.include and args.exclude as lists of strings
        fasta_filter(args)
    if args.fastaMode == "gaps":
        print("## FASTA gaps to BED tabulation ##")
        validate_f_gaps(args)
        fasta_gaps_to_bed(args)
    if args.fastaMode == "grabber":
        print("## FASTA sequence grabber ##")
        validate_f_grabber(args) # sets args.targets as a deduplicated list
        fasta_grabber(args)
    if args.fastaMode == "ids":
        print("## FASTA identifiers ##")
        validate_f_ids(args)
        fasta_ids(args)
    if args.fastaMode == "lengths":
        print("## FASTA lengths ##")
        validate_f_lengths(args)
        fasta_lengths(args)
    if args.fastaMode == "rc":
        print("## FASTA reverse complementation ##")
        validate_f_rc(args) # sets args.toRC as a set (of IDs to RC) or as True (ALL IDs are to be RC'd)
        fasta_rc(args)
    if args.fastaMode == "rename":
        print("## FASTA sequence renaming ##")
        validate_f_rename(args)
        fasta_rename(args)
    if args.fastaMode == "setops":
        print("## FASTA sequence ID set operations ##")
        validate_f_setops(args)
        fasta_setops(args)
    if args.fastaMode == "slice":
        print("## FASTA slicing ##")
        validate_f_slice(args) # sets args.slices with updated formatting
        fasta_slice(args)
    if args.fastaMode == "softmask":
        print("## FASTA softmask to BED tabulation ##")
        validate_f_softmask(args)
        fasta_softmask_to_bed(args)
    if args.fastaMode == "stats":
        print("## FASTA statistics ##")
        validate_f_stats(args)
        fasta_stats(args)
    
    if args.fastaMode == "to":
        validate_f_to(args)
        if args.fastaToMode == "fasta":
            print("## FASTA to FASTA re-formatter ##")
            validate_f_to_fasta(args)
            fasta_to_fasta(args)
        if args.fastaToMode == "msa":
            print("## FASTA to MSA alignment ##")
            validate_f_to_msa(args)
            fasta_to_msa(args)
    
    print("FASTA handling complete!")

def gmain(args):
    # Split into sub-mode-specific functions
    if args.gff3Mode == "annotate":
        print("## GFF3 attribute annotation ##")
        validate_g_annotate(args) # sets args.columnAttributeDelimiter
        gff3_annotate(args)
    if args.gff3Mode == "filter":
        print("## GFF3 filtering ##")
        validate_g_filter(args) # sets args.regions
        gff3_filter(args)
    if args.gff3Mode == "merge":
        print("## GFF3 merge ##")
        validate_g_merge(args)
        gff3_merge(args)
    if args.gff3Mode == "pcr":
        print("## GFF3 PCR model ##")
        validate_g_pcr(args)
        gff3_pcr(args)
    if args.gff3Mode == "rc":
        print("## GFF3 reverse complementation ##")
        validate_g_rc(args) # sets args.toRC as a set (of IDs to RC) or as True (ALL IDs are to be RC'd)
        gff3_rc(args)
    if args.gff3Mode == "relabel":
        print("## GFF3 relabelling ##")
        validate_g_relabel(args)
        gff3_relabel(args)
    if args.gff3Mode == "sort":
        print("## GFF3 hierarchical sort ##")
        validate_g_sort(args)
        gff3_sort(args)
    if args.gff3Mode == "stats":
        print("## GFF3 statistics ##")
        validate_g_stats(args)
        gff3_stats(args)
    
    if args.gff3Mode == "miniprot":
        validate_g_mp(args)
        if args.gff3MiniprotMode == "reformat":
            print("## Reformat miniprot into a proper GFF3 ##")
            validate_g_mp_reformat(args)
            gff3_mp_reformat(args)
        if args.gff3MiniprotMode == "resolve":
            print("## Resolve overlapping miniprot annotations ##")
            validate_g_mp_resolve(args)
            gff3_mp_resolve(args)
    
    if args.gff3Mode == "to":
        validate_g_to(args)
        if args.gff3ToMode == "fasta":
            print("## GFF3 to FASTA conversion ##")
            validate_g_to_fasta(args)
            gff3_to_fasta(args)
        if args.gff3ToMode == "tsv":
            print("## GFF3 to TSV conversion ##")
            validate_g_to_tsv(args)
            gff3_to_tsv(args)
        if args.gff3ToMode == "gff3":
            print("## GFF3 to GFF3 re-formatter ##")
            validate_g_to_gff3(args)
            gff3_to_gff3(args)
    
    print("GFF3 handling complete!")

def pmain(args):
    # Split into sub-mode-specific functions
    if args.homologsMode == "annotate":
        print("## Homologs annotation with GFF3 details ##")
        validate_p_annotate(args)
        homologs_annotate(args)
    if args.homologsMode == "to":
        validate_p_to(args)
        if args.homologsToMode == "bedpe":
            print("## Homologs to BEDPE conversion ##")
            validate_p_to_bedpe(args)
            homologs_to_bedpe(args)
    
    print("Homologs handling complete!")

def irfmain(args):
    irf_to_gff3(args)
    
    print("IRF handling complete!")

def qcmain(args):
    # Split into sub-mode-specific functions
    if args.qcMode == "compleasm":
        validate_qc_compleasm(args)
        if args.compleasmMode == "set_optimise":
            print("## compleasm haplotype set optimisation ##")
            validate_qc_compleasm_set_optimise(args) # sets args.tableFiles and args.setFileNames
            qc_compleasm_set_optimise(args)
        if args.compleasmMode == "tabulate":
            print("## compleasm results tabulation ##")
            validate_qc_compleasm_tabulate(args) # sets args.summaryFiles
            qc_compleasm_tabulate(args)
    if args.qcMode == "fasta":
        validate_qc_fasta(args)
        if args.qcFastaMode == "tabulate":
            print("## FASTA statistics tabulation ##")
            validate_qc_fasta_tabulate(args) # sets args.statsFiles
            qc_fasta_tabulate(args)
    if args.qcMode == "fastqc":
        validate_qc_fastqc(args)
        if args.fastqcMode == "tabulate":
            print("## FastQC results tabulation ##")
            validate_qc_fastqc_tabulate(args) # sets args.samples and args.sampleNames
            qc_fastqc_tabulate(args)

def rmmain(args):
    # Split into sub-mode-specific functions
    if args.repeatmaskerMode == "classify":
        print("## RepeatMasker class/family relabelling ##")
        validate_rm_classify(args)
        repeatmasker_classify(args)

def rnammermain(args):
    rnammer_reformat(args)
    
    print("RNAmmer handling complete!")

if __name__ == "__main__":
    main()
