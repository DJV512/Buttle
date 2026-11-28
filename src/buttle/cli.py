import argparse, sys
lazy from pathlib import Path
lazy from importlib.resources import files
lazy from . import buttle_rust as btrust
lazy from . import comparisons as btcomp
lazy from . import constants as btc
lazy from . import multiple_alignment as btmsa
lazy from . import pairwise as btpa
lazy from . import renderers as btr
lazy from . import sequences as bts
lazy from . import validation as btv
lazy from . import fasta as btf
lazy from . import dialogs as btdi
lazy from .models import alignments as btma
lazy from .models import molecules as btmm
lazy from .antibody import detect as btad
lazy from .antibody import germline as btag


def main():

    # Argument Parser Construction

    parser = argparse.ArgumentParser(
        prog="buttle",
        usage="buttle <command> [options]",
        add_help=False,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )

    parser.add_argument(
        "-h","--help",
        action="store_true"
        )
    
    subparsers = parser.add_subparsers(
        title="programs",        
        metavar=""
        )

    parser_transcribe = subparsers.add_parser(
        "transcribe",
        help="Transcribe a DNA sequence into RNA."
    )
    parser_transcribe.add_argument(
        "dna",
        help="Provide a DNA sequence to transcribe into RNA."
    )
    parser_transcribe.set_defaults(func=cli_transcribe)


    parser_translate = subparsers.add_parser(
        "translate",
        help="Translate a DNA sequence into protein."
    )
    parser_translate.add_argument(
        "dna",
        help="Provide a DNA sequence to translate into protein."
    )
    parser_translate.set_defaults(func=cli_translate)


    parser_rcomp = subparsers.add_parser(
        "rcomp",
        help="Return the reverse complement of a DNA sequence."
    )
    parser_rcomp.add_argument(
        "dna",
        help="Provide a DNA sequence to receive back the reverse complement sequence."
    )
    parser_rcomp.set_defaults(func=cli_reverse_comp)


    parser_gc = subparsers.add_parser(
        "gc",
        help = "Return the GC content of a DNA sequence."
    )
    parser_gc.add_argument(
        "dna",
        help="Provide a DNA sequence to return the GC content."
    )
    parser_gc.set_defaults(func=cli_gc)


    parser_charge = subparsers.add_parser(
        "charge",
        help="Return the net charge of a protein sequence."
    )
    parser_charge.add_argument(
        "protein",
        help="Provide a protein sequence and receive back the net charge of that protein."
    )
    parser_charge.set_defaults(func=cli_charge)


    parser_mw = subparsers.add_parser(
        "mw",
        help="Return the molecular weight of a protein sequence."
    )
    parser_mw.add_argument(
        "protein",
        help="Provide a protein sequence and receive back the molecular weight of that protein."
    )
    parser_mw.set_defaults(func=cli_mw)


    parser_ec = subparsers.add_parser(
        "ec",
        help="Return the extinction coefficient of a protein sequence."
    )
    parser_ec.add_argument(
        "protein",
        help="Provide a protein sequence and receive back the extinction coefficient of that protein."
    )
    parser_ec.set_defaults(func=cli_ec)


    parser_props = subparsers.add_parser(
        "props",
        help="Return the molecular weight, extinction coefficient, and charge of a protein sequence."
    )
    parser_props.add_argument(
        "protein",
        help="Provide a protein sequence and receive back the extinction coefficient, molecular weight, and charge of that protein."
    )
    parser_props.set_defaults(func=cli_props)


    parser_glycosylation = subparsers.add_parser(
        "glycosylation",
        help = "Returns the protein sequence with N-linked glycosylation sites highlighted, if they are present."
    )
    parser_glycosylation.add_argument(
        "protein",
        help="Provide a protein sequence to locate potential N-linked glycosylation sites."
    )
    parser_glycosylation.set_defaults(func=cli_glycosylation)


    parser_motifs = subparsers.add_parser(
        "motifs",
        help = "Given 2 protein sequences, looks for regions of amino acid similarity."
    )
    parser_motifs.add_argument(
        "s1",
        help="First sequence for comparison."
    )
    parser_motifs.add_argument(
        "s2",
        help="Second sequence for comparison."
    )
    parser_motifs.set_defaults(func=cli_motifs)


    parser_length = subparsers.add_parser(
        "length",
        help = "Given a protein or DNA sequence, returns the length of the sequence."
    )
    parser_length.add_argument(
        "sequence",
        help = "Sequence to determine the length of."
    )
    parser_length.set_defaults(func=cli_length)


    parser_find_pos = subparsers.add_parser(
        "find_pos",
        help = "Given a protein or DNA sequence, and a search string, returns the position of the search string in the sequence, if it exists."
    )
    parser_find_pos.add_argument(
        "sequence",
        help = "Sequence to search in."
    )
    parser_find_pos.add_argument(
        "search_string",
        help = "Sequence to search for."
    )
    parser_find_pos.set_defaults(func=cli_find_pos)


    parser_pairwise_dna = subparsers.add_parser(
        "dna_align",
        help = "Align two given DNA sequences."
    )
    parser_pairwise_dna.add_argument(
        "dna1",
        help = "Sequence 1 for alignment."
    )
    parser_pairwise_dna.add_argument(
        "dna2",
        help = "Sequence 2 for alignment."
    )
    parser_pairwise_dna.add_argument(
        "--diff",
        action="store_true",
        help = "This option will output dots for bases that are identical to the first sequence."
    )
    parser_pairwise_dna.add_argument(
        "--name1",
        metavar = "NAME",
        help = "The name of sequence 1. Defaults to '1'."
    )
    parser_pairwise_dna.add_argument(
        "--name2",
        metavar = "NAME",
        help = "The name of sequence 2. Defaults to '2'."
    )
    parser_pairwise_dna.add_argument(
        "--save",
        nargs="?",
        const=True,
        metavar = "ALIGNED_IMAGE",
        help = "Save alignment to ALIGNED_IMAGE, or choose a filename interactively."
    )
    parser_pairwise_dna.add_argument(
        "--output",
        nargs="?",
        const=True,
        metavar = "ALIGNED_FASTA",
        help = "Save aligned file to ALIGNED_FASTA, or choose a filename interactively."
    )
    parser_pairwise_dna.add_argument(
        "--wrap",
        metavar = "N",
        type = _positive_int,
        default = 300,
        help = "Specify how many residues of the alignment are rendered per line (image only). Defaults to 300."
    )
    parser_pairwise_dna.add_argument(
        "--real-ruler",
        nargs="?",
        const = 1,
        type = _positive_int,
        default = None,
        metavar = "START",
        help = "This option will display the ruler (image only) based on the amino acid numbers of the reference sequence, starting at START (defaults to 1)."
    )
    parser_pairwise_dna.add_argument(
        "--consensus",
        action = "store_true",
        help = "This option will add a consensus sequence to the bottom of the alignment."
    )
    parser_pairwise_dna.add_argument(
        "--backend",
        choices=("python", "rust"),
        default="rust",
        help = "Choose whether to use the rust implementation (compiled, default) or python (much slower for large numbers of sequences.)"
    )
    parser_pairwise_dna.set_defaults(func=cli_dna_align)


    parser_pairwise_protein = subparsers.add_parser(
        "protein_align",
        help = "Align two given protein sequences."
        )
    parser_pairwise_protein.add_argument(
        "seq1",
        help = "Sequence 1 for alignment."
    )
    parser_pairwise_protein.add_argument(
        "seq2",
        help = "Sequence 2 for alignment."
    )
    parser_pairwise_protein.add_argument(
        "--diff",
        action="store_true",
        help = "This option will output dots for amino acids that are identical to the first sequence."
    )
    parser_pairwise_protein.add_argument(
        "--name1",
        metavar = "NAME",
        help = "The name of sequence 1. Defaults to '1'."
    )
    parser_pairwise_protein.add_argument(
        "--name2",
        metavar = "NAME",
        help = "The name of sequence 2. Defaults to '2'."
    )
    parser_pairwise_protein.add_argument(
        "--save",
        nargs="?",
        const=True,
        metavar = "ALIGNED_IMAGE",
        help = "Save alignment to ALIGNED_IMAGE, or choose a filename interactively."
    )
    parser_pairwise_protein.add_argument(
        "--output",
        nargs="?",
        const=True,
        metavar = "ALIGNED_FASTA",
        help = "Save aligned file to ALIGNED_FASTA, or choose a filename interactively."
    )
    parser_pairwise_protein.add_argument(
        "--wrap",
        metavar = "N",
        type = _positive_int,
        default = 300,
        help = "Specify how many residues of the alignment are rendered per line (image only). Defaults to 300."
    )
    parser_pairwise_protein.add_argument(
        "--real-ruler",
        nargs="?",
        const = 1,
        type = _positive_int,
        default = None,
        metavar = "START",
        help = "This option will display the ruler (image only) based on the amino acid numbers of the reference sequence, starting at START (defaults to 1)."
    )
    parser_pairwise_protein.add_argument(
        "--consensus",
        action = "store_true",
        help = "This option will add a consensus sequence to the bottom of the alignment."
    )
    parser_pairwise_protein.add_argument(
        "--backend",
        choices=("python", "rust"),
        default="rust",
        help = "Choose whether to use the rust implementation (compiled, default) or python (much slower for large numbers of sequences.)"
    )
    parser_pairwise_protein.set_defaults(func=cli_protein_align)


    parser_msa = subparsers.add_parser(
        "msa",
        help = "Aligned multiple protein sequences, provided in a fasta file or a fasta formmated string."
    )
    parser_msa.add_argument(
        "file",
        help = "Input fasta file, or a fasta-formatted string."
    )
    parser_msa.add_argument(
        "--diff",
        action = "store_true",
        help = "This option will output dots for amino acids that are identical to the first sequence."
    )
    parser_msa.add_argument(
        "--consensus",
        action = "store_true",
        help = "This option will add a consensus sequence to the bottom of the alignment."
    )
    parser_msa.add_argument(
        "--wrap",
        metavar = "N",
        type = _positive_int,
        default = 300,
        help = "Specify how many residues of the alignment are rendered per line (image only). Defaults to 300."
    )
    parser_msa.add_argument(
        "--real-ruler",
        nargs="?",
        const = 1,
        type = _positive_int,
        default = None,
        metavar = "START",
        help = "This option will display the ruler (image only) based on the amino acid numbers of the reference sequence, starting at START (defaults to 1)."
    )
    parser_msa.add_argument(
        "--save",
        nargs="?",
        const=True,
        metavar = "ALIGNED_IMAGE",
        help = "Save alignment to ALIGNED_IMAGE, or choose a filename interactively."
    )
    parser_msa.add_argument(
        "--output",
        nargs="?",
        const=True,
        metavar = "ALIGNED_FASTA",
        help = "Save aligned file to ALIGNED_FASTA, or choose a filename interactively."
    )
    parser_msa.add_argument(
        "--backend",
        choices=("python", "rust"),
        default="rust",
        help = "Choose whether to use the rust implementation (compiled, default) or python (much slower for large numbers of sequences.)"
    )
    parser_msa.add_argument(
        "--gap-extend",
        metavar = "N",
        type = _non_positive_int,
        default = -3,
        help = "Specify the profile merge level affine gap extend penalty. Defaults to -3."
    )
    parser_msa.add_argument(
        "--gap-open",
        metavar = "N",
        type = _non_positive_int,
        default = -10,
        help = "Specify the profile merge level affine gap open penalty. Defaults to -10."
        )
    parser_msa.add_argument(
        "--stop-action",
        choices=("error", "truncate", "exclude"),
        default = "error",
        help = "Determines behavior when translated protein sequences contain stop codons. Defaults to raising an error."
    )
    parser_msa.add_argument(
        "--molecule-type",
        choices=("auto", "protein", "dna"),
        default = "auto",
        help = "Specify whether the FASTA file should be parsed as DNA or Protein. Defaults to auto-detection."
    )
    parser_msa.add_argument(
        "--tree",
        action="store_true",
        help="Print the hierarchical guide tree used to construct the alignment.",
    )
    parser_msa.set_defaults(func=cli_msa)


    parser_identity = subparsers.add_parser(
        "identity",
        help = "Returns all pairwise sequence identities from an input FASTA file or FASTA-formatted string."
    )
    parser_identity.add_argument(
        "file",
        help = "Input fasta file, or a fasta-formatted string."
    )
    parser_identity.set_defaults(func=cli_identity)


    parser_detect = subparsers.add_parser(
        "detect",
        help = "Find an antibody heavy or light variable sequence in a given DNA sequence"
    )
    parser_detect.add_argument(
        "input",
        nargs = "?",
        default = None,
        metavar = "FASTA_FOLDER",
        help = "Folder containing FASTA files. Opens a dialog if omitted. Provide --file to use an individual file as input."
    )
    parser_detect.add_argument(
        "output",
        nargs= "?",
        default = None,
        metavar = "OUTPUT_FILE",
        help = "Output filename. Opens save dialog if omitted."
    )
    parser_detect.add_argument(
        "--file",
        action = "store_true",
        help = "Process a single FASTA file instead of a folder."
    )
    parser_detect.add_argument(
        "--backend",
        choices=("rust","python"),
        default="rust",
        help = "Choose to use the Rust implementation (compiled, default) or Python."
    )
    parser_detect.set_defaults(func=cli_detect)


    parser_germline = subparsers.add_parser(
        "germline",
        help = "Returns the most likely germline gene segment from a given antibody sequence"
    )
    parser_germline.add_argument(
        "input",
        metavar="SEQUENCE/FASTA",
        help = "The antibody segment to assign to germline. A string, or FASTA file location if --file is also provided."
    )
    parser_germline.add_argument(
        "species",
        metavar="SPECIES",
        choices = ("human", "mouse", "alpaca"),
        help = "The species to search against."
    )
    parser_germline.add_argument(
        "gene_segments",
        nargs="*",
        choices=("H", "K", "L", "HV", "HJ", "KV", "KJ", "LV", "LJ"),
        default=["H", "K", "L"],
        help = "The gene segment or segments to search against (default: H K L)."
    )
    parser_germline.add_argument(
        "--file",
        action="store_true",
        help = "Supply this argument if you are giving a FASTA file location as input."
    )
    parser_germline.add_argument(
        "--image",
        nargs="?",
        metavar="FILE",
        const = True,
        help = "Save a pairwise alignment image with the closest germline gene segment."
    )
    parser_germline.add_argument(
        "--backend",
        choices = ("rust", "python"),
        default = "rust",
        help = "Choose to use the Rust implementation (compiled, default) or Python."
    )
    parser_germline.set_defaults(func=cli_germline)

    args = parser.parse_args()

    if args.help:
        print(btc.MY_HELP)
        return

    if hasattr(args, "func"):
        try:
            args.func(args)
        except ValueError as error: 
            print(error, file=sys.stderr)
            sys.exit(1)
    else:
        parser.print_help()


# CLI Function Dispatchers

def cli_transcribe(args):
    dna = btmm.DNA(name="", sequence=args.dna)
    print(f"{btc.RED_TERM}{dna.transcribe()}{btc.RESET}")


def cli_translate(args):
    dna = btmm.DNA(name="", sequence=args.dna)
    f1, f2, f3 = dna.translate()
    print(f"{btc.RED_TERM}Frame 1: {f1}")
    print(f"Frame 2: {f2}")
    print(f"Frame 3: {f3}{btc.RESET}")


def cli_reverse_comp(args):
    dna = btmm.DNA(name="", sequence=args.dna)
    print(f"{btc.RED_TERM}{dna.reverse_comp()}{btc.RESET}")


def cli_gc(args):
    dna = btmm.DNA(name="", sequence=args.dna)
    length, contents, at_content, gc_content = dna.gc()
    print(f"{btc.RED_TERM}Total bases:{btc.RESET} {length}")
    print(f"{btc.RED_TERM}A:{btc.RESET} {contents["A"]}")
    print(f"{btc.RED_TERM}C:{btc.RESET} {contents["C"]}")
    print(f"{btc.RED_TERM}G:{btc.RESET} {contents["G"]}")
    print(f"{btc.RED_TERM}T:{btc.RESET} {contents["T"]}")
    print(f"{btc.RED_TERM}AT Content:{btc.RESET} {at_content:.2f}")
    print(f"{btc.RED_TERM}GC Content:{btc.RESET} {gc_content:.2f}")


def cli_charge(args):
    protein = btmm.Protein(name="", sequence=args.protein)
    print(f"{btc.RED_TERM}Charge = {protein.charge()}{btc.RESET}")


def cli_mw(args):
    protein = btmm.Protein(name="", sequence=args.protein)
    print(f"{btc.RED_TERM}Molecular Weight = {protein.mw():.1f}{btc.RESET}")


def cli_ec(args):
    protein = btmm.Protein(name="", sequence=args.protein)
    print(f"{btc.RED_TERM}Extinction Coefficient = {protein.ec()}{btc.RESET}")


def cli_props(args):
    protein = btmm.Protein(name="", sequence=args.protein)
    print(f"{btc.RED_TERM}Molecular Weight = {protein.mw():.1f}{btc.RESET}")
    print(f"{btc.RED_TERM}Charge = {protein.charge()}{btc.RESET}")
    print(f"{btc.RED_TERM}Extinction Coefficient = {protein.ec()}{btc.RESET}")


def cli_glycosylation(args):
    protein = btmm.Protein(name="", sequence=args.protein)
    sites = protein.glycosylation()
    if len(sites) == 0:
        print("No N-linked glycosylation sites found.")
    else:    
        for i, aa in enumerate(args.protein):
            aa = aa.upper()
            if i not in sites and i-1 not in sites and i-2 not in sites:
                print(aa, end="")
            else:
                print(f"{btc.RED_TERM}{aa}{btc.RESET}", end="")
        print()


def cli_motifs(args):
    protein1 = btmm.Protein(name="", sequence=args.s1)
    protein2 = btmm.Protein(name="", sequence=args.s2)
    similars = btcomp.motifs(protein1, protein2)
    if not similars:
        print("No significant similarity found.")
    for key in similars:
        print(f"{btc.RED_TERM}Peptide size = {key[0]}. Threshold of similarity = {key[1]}.{btc.RESET}")
        for ((peptide1, start1, end1), (peptide2, start2, end2), score) in similars[key]:
            print(f"{start1}-{peptide1}-{end1}")
            print(f"{start2}-{peptide2}-{end2}")
            print(f"Score: {score}/{key[0]} ({score/key[0]:.1%})")
            print()


def cli_length(args):
    print(f"Length: {btc.RED_TERM}{bts.length(args.sequence)}{btc.RESET}")


def cli_find_pos(args):
    hits = bts.find_position(args.sequence, args.search_string)
    if not hits:
        print("Not found")
    else:
        print("Found!")
        for hit in hits:
            print(f"At position: {btc.RED_TERM}{hit}{btc.RED_TERM}")


def cli_dna_align(args):
    dna1 = btmm.DNA("", args.dna1, allow_n=True)
    dna2 = btmm.DNA("", args.dna2, allow_n=True)


    if args.backend == "rust":
        btv.check_alignment_size(len(dna1.sequence), len(dna2.sequence), backend="rust")
        align1, align2 = btrust._align(dna1.sequence, dna2.sequence, "dna")
        align1 = list(align1)
        align2 = list(align2)
    elif args.backend == "python":
        align1, align2 = btpa.pairwise_align(dna1, dna2)
    else:
        raise ValueError(f"Unrecognized backend {args.backend}.")

    profile = btma.Profile(
        name = [args.name1 or "1", args.name2 or "2"],
        alignment = [align1, align2],
        molecule_type = "dna"
    )

    if args.consensus:
        profile.add_consensus()
        consensus = True
    else:
        consensus = False

    _output_alignment(profile, args, consensus)


def cli_protein_align(args):
    protein1 = btmm.Protein("", args.seq1, allow_sep=True)
    protein2 = btmm.Protein("", args.seq2, allow_sep=True)

    if args.backend == "rust":
        btv.check_alignment_size(len(protein1.sequence), len(protein2.sequence), backend="rust")
        align1, align2 = btrust._align(protein1.sequence, protein2.sequence, "protein")
        align1 = list(align1)
        align2 = list(align2)
    elif args.backend == "python":
        align1, align2 = btpa.pairwise_align(protein1, protein2)
    else:
        raise ValueError(f"Unrecognized backend {args.backend}.")

    profile = btma.Profile(
        name = [args.name1 or "1", args.name2 or "2"],
        alignment = [align1, align2],
        molecule_type = "protein"
    )

    if args.consensus:
        profile.add_consensus()
        consensus = True
    else:
        consensus = False

    _output_alignment(profile, args, consensus)


def cli_msa(args):
    profile = btmsa.msa(args.file, int(args.gap_open), int(args.gap_extend), args.backend, args.molecule_type, args.stop_action, args.tree)
    
    if args.consensus:
        profile.add_consensus()
        consensus = True
    else:
        consensus = False

    _output_alignment(profile, args, consensus)
    

def cli_identity(args):
    identities = btcomp.identity(args.file)
    for key in identities:
        print(key, f"{identities[key]:.3f}")


def cli_detect(args):

    # Check if the input folder or file was supplied.
    # If not, open a dialog to provide the folder.
    if args.input is None:
        if args.file:
            input_path = btdi.get_open_filename()
            if not input_path:
                print("Input file selection cancelled.")
                return
        else:
            input_path = btdi.get_open_foldername()
            if not input_path:
                print("Input folder selection cancelled.")
                return
    else:
        input_path = args.input

    # Check if the output file was supplied.
    # If not, open a dialog to provide the filename.
    if args.output is None:
        output_path = btdi.get_detect_save_filename()
        if not output_path:
            print("Output file selection cancelled")
            return
    else:
        output_path = args.output

    # Convert input path to a Path object and determine if file or folder.
    # If folder, compile FASTA files within into a list.
    input_path = Path(input_path)

    if input_path.is_dir():
        fasta_files = [f for f in input_path.iterdir() if f.is_file() and f.suffix.lower() in {".fasta", ".fa", ".fna", ".seq", ".txt"}]
    else:
        fasta_files = [input_path]

    # Prevent the output file from being processed as input.
    output_path = Path(output_path).resolve()
    if input_path.is_dir():
        fasta_files = [file for file in fasta_files if file.resolve() != output_path]
    elif input_path.resolve() == output_path:
        raise ValueError(f"Output file cannot also be the input file: {output_path}")
    if not fasta_files:
        raise ValueError("No input FASTA files found.")
    
    # Pre-load antibody reference profiles.
    reference_dir = files("buttle").joinpath("data", "antibody_profiles")
    references = {
        "heavy": btma.Profile.from_json(reference_dir / "heavy_reference.json"),
        "kappa": btma.Profile.from_json(reference_dir /  "kappa_reference.json"),
        "lambda": btma.Profile.from_json(reference_dir / "lambda_reference.json"),
    }

    # Open the output file, process the FASTA files, and write relevant output
    with open(output_path, "w") as f:

        # Go through each file in the list of FASTA files
        for file in fasta_files:
            results = {}
            peptides = btf.prepare_sanger_fasta(str(file))
            for peptide in peptides:
                for chain in references:
                    score, sequence = btad.align_to_profile(references[chain], peptide, args.backend)
                    if score > 0:
                        if peptide.name not in results:
                            results[peptide.name] = {}

                        results[peptide.name][chain] = {
                            "score": score,
                            "sequence": sequence
                        }

            # Write the best scores for each peptide to the output file
            for peptide_name, chains in results.items():
                best_chain = max(chains, key=lambda chain: chains[chain]["score"])
                best_result = chains[best_chain]
                best_score = best_result["score"]
                best_sequence = best_result["sequence"]

                f.write(f"File: {file.name}\n")
                f.write(f"Peptide: {peptide_name}\n")
                f.write(f"Chain: {best_chain}\n")
                f.write(f"Score: {best_score:.2f}\n")
                f.write(f"Sequence: {best_sequence}\n")
                if best_sequence == btc.MYELOMA_FRAMESHIFTED_KAPPA:
                    f.write("Warning: Myeloma Frameshifted Kappa\n")
                f.write("\n")


def cli_germline(args):
    chain_segments = {
        "H": ("HV", "HJ"),
        "K": ("KV", "KJ"),
        "L": ("LV", "LJ"),
    }
    final_segments = set()
    for segment in args.gene_segments:
        if segment not in chain_segments:
            final_segments.add(segment)
        else:
            for sub_segment in chain_segments[segment]:
                final_segments.add(sub_segment)
    final_segments = sorted(final_segments, key=lambda segment: (segment[0], segment[1] == "J"))

    if args.species == "alpaca":
        final_segments = [segment for segment in final_segments if segment.startswith("H")]

    if args.image:
        chains = {segment[0] for segment in final_segments}
        if len(chains) != 1:
            raise ValueError("Image output requires segments from one chain: H, K, or L.")

    # Parse the input as a file or string, depending on the --file flag
    if args.file:
        molecule = btf.parse_fasta(args.input)
    else:
        molecule = btf.parse_fasta(f">input\n{args.input}")

    if len(molecule) != 1:
        raise ValueError("Please provide only one sequence to check.")
    else:
        molecule = molecule[0]


    results_dict = btag.assign_germline(molecule, args.species, final_segments, args.backend)

    for segment in results_dict:
        print(f"{"Germline gene":<20}{"percent_identity":>18}{"identities":>14}")
        print("-" * 52)
        for name, data in results_dict[segment]:
            print(
                f"{name.split("|")[1]:<20}"
                f"{data["percent_identity"]:>17.2f}%"
                f"{data["identities"]:>14}"
            )
        print()
        print()

    if args.image is True:
        args.save = btdi.get_image_save_filename()
    elif isinstance(args.image, str):
        args.save = args.image
    else:
        args.save = None

    if args.save:
        selected_hits = [results_dict[segment][0] for segment in final_segments]

        germline_sequence = "".join(hit["germ_seq"] for name, hit in selected_hits)
        germline_name = "_".join(name.split("|")[1] for name, hit in selected_hits)

        if isinstance(molecule, btmm.DNA):
            germline = btmm.DNA(germline_name, germline_sequence, allow_n=True)
            molecule_type = "dna"
        else:
            germline = btmm.Protein(germline_name, germline_sequence)
            molecule_type = "protein"

        align1, align2 = btpa.pairwise_align(germline, molecule)

        final_profile = btma.Profile(name=[germline_name, "Query"], alignment=[align1, align2], molecule_type=molecule_type)

        args.diff = True
        args.wrap = 300
        args.real_ruler = None
        args.output = False
        _output_alignment(final_profile, args, consensus=False)
    


def _output_alignment(profile:btma.Profile, args, consensus:bool):
    if args.save:
        filename = args.save

        # If no filename provided, use dialog window to choose location and filename.
        if filename is True:
            filename = btdi.get_image_save_filename()
        if not filename:
            print("Aligned image save cancelled.")
            return

        # Determine the requested image format
        suffix = Path(filename).suffix.lower()
        if suffix == ".png":
            scale = 1
        elif suffix in [".tif", ".tiff"]:
            scale = 4
        else:
            raise ValueError(f"Unsupported image format {suffix}.")

        # Render the alignment properly, then save it as an image
        image = btr.render_alignment_image(profile, scale, wrap=args.wrap, start=args.real_ruler, consensus=consensus, diff=args.diff)
        btr.save_alignment_image(image, suffix, filename=filename)

    else:

        # Terminal output
        btr.print_alignment(profile, consensus=consensus, diff=args.diff)

    if args.output:
        filename = args.output

        # If no filename provided, use dialog window to choose location and filename.
        if filename is True:
            filename = btdi.get_text_save_filename()
        if not filename:
            print("Aligned FASTA save cancelled.")
            return

        # Validate the request file type
        suffix = Path(filename).suffix.lower()
        if suffix not in [".txt", ".fasta"]:
            raise ValueError(f"Unsupported fasta format {suffix}.")

        # Output the aligned FASTA
        btf.save_fasta_file_from_aligned_profile(profile, filename)



def _positive_int(value:str):
    try:
        value = int(value)
        if value < 1:
            raise ValueError
    except ValueError:
        raise argparse.ArgumentTypeError("Ruler start must be a positive integer.")
    return value


def _non_positive_int(value:str):
    try:
        value = int(value)
        if value > 0:
            raise ValueError
    except ValueError:
        raise argparse.ArgumentTypeError("Gap penalty must be a non positive integer.")
    return value


    
if __name__ == "__main__":
    main()