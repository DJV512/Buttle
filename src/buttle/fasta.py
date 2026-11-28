from .models import molecules as btmm
from .models import alignments as btma
from pathlib import Path
from . import constants as btc



def parse_fasta(
        source: str,
        molecule_type: str = "auto",
        allow_sep: bool = False,
        allow_n: bool = False,
        stop_action: str = "error",
    ) -> list[btmm.Protein] | list[btmm.DNA]:
    """
    Parse a FASTA file or formatted string into Protein or DNA objects.

    When molecule_type="auto", infer the molecule type from the
    combined sequence alphabet. Explicit molecule types override detection.
    """

    # If given an empty string, or no sequence input, raise an error.
    if not source:
        raise ValueError("No sequences found.")

    # Validate stop-codon handling.
    if stop_action not in {"error", "truncate", "exclude"}:
        raise ValueError(f"Unsupported stop action: {stop_action}")

    # Determine whether the source is FASTA-formatted text or a file.
    if source.lstrip().startswith(">"):
        check_fasta_string(source)
        data = source.splitlines()

    elif Path(source).is_file():
        path = Path(source)
        check_fasta_file(path)

        with path.open("r") as f:
            data = f.readlines()

    else:
        raise ValueError(f"Unreadable source {source}.")

    # Parse FASTA records.
    # Sequences may span multiple lines, with blank lines permitted.
    sequences = []
    name = None
    sequence = ""

    for line in data:
        line = line.strip()

        if line.startswith(">"):

            # Finalize the previous record before starting another.
            if name is not None:
                if not sequence:
                    raise ValueError(f"Missing sequence for header {name!r}")
                sequences.append(btmm.Sequence(name=name, sequence=sequence))
            name = line[1:].strip()
            sequence = ""

        elif line:
            if name is None:
                raise ValueError("FASTA sequence found before first header.")
            sequence += line.upper()

    # Validate and append the final record.
    if name is None:
        raise ValueError("No FASTA records found.")
    if not sequence:
        raise ValueError(f"Missing sequence for header {name!r}")
    sequences.append(btmm.Sequence(name=name, sequence=sequence))

    # Check to make sure there are no duplicate names.
    names = [seq.name for seq in sequences]
    if len(names) != len(set(names)):
        raise ValueError("FASTA sequence names must be unique.")

    # Construct the initial alphabet.
    base_or_aa = set()
    amino_acids = set(btc.AMINO_ACIDS)

    for seq in sequences:
        base_or_aa.update(seq.sequence)

    # Process stop codons according to the requested behavior.
    if "*" in base_or_aa:
        if stop_action == "error":
            raise ValueError("Protein sequences contain stop codons.")

        elif stop_action == "truncate":
            for seq in sequences:
                seq.sequence = seq.sequence.split("*")[0]
                if not seq.sequence:
                    raise ValueError(f"Sequence {seq.name!r} is empty after stop-codon truncation.")

        elif stop_action == "exclude":
            sequences = [seq for seq in sequences if "*" not in seq.sequence]

    if not sequences:
        raise ValueError("No sequences remain after stop-codon processing.")

    # Rebuild the alphabet after truncation or exclusion.
    base_or_aa = set()
    for seq in sequences:
        base_or_aa.update(seq.sequence)

    # Construct Protein or DNA objects.
    if molecule_type == "protein":
        final_sequences = [btmm.Protein(seq.name, seq.sequence, allow_sep=allow_sep) for seq in sequences]

    elif molecule_type == "dna":
        final_sequences = [btmm.DNA(seq.name, seq.sequence, allow_n=allow_n) for seq in sequences]

    elif molecule_type == "auto":
        if base_or_aa.issubset(set("ACGT")):
            final_sequences = [btmm.DNA(seq.name, seq.sequence, allow_n=False) for seq in sequences]

        elif base_or_aa.issubset(set("ACGNT")):
            final_sequences = [btmm.DNA(seq.name, seq.sequence, allow_n=True) for seq in sequences]

        elif base_or_aa.issubset(amino_acids | {"X"}):
            final_sequences = [btmm.Protein(seq.name, seq.sequence, allow_sep=False) for seq in sequences]

        elif base_or_aa.issubset(amino_acids | {"X"} | {"|"}):
            final_sequences = [btmm.Protein(seq.name, seq.sequence, allow_sep=True) for seq in sequences]

        else:
            raise ValueError("Auto detection could not resolve molecule type.")

    else:
        raise ValueError(f"Unsupported molecule type: {molecule_type}")

    if not final_sequences:
        raise ValueError("No valid DNA or Protein sequences were found.")

    return final_sequences


def check_fasta_file(path: Path) -> None:
    if path.stat().st_size > btc.MAX_FASTA_BYTES:
        raise ValueError("FASTA file exceeds size limit")


def check_fasta_string(source: str) -> None:
    if len(source.encode("utf-8")) > btc.MAX_FASTA_BYTES:
        raise ValueError("FASTA string input exceeds size limit")


def save_fasta_file_from_molecule_list(
        molecules: list[btmm.Protein | btmm.DNA], 
        filename:str
    ) -> None:
    '''
    Save a FASTA file from a list of Protein or DNA objects.
    '''

    if not all(isinstance(m, (btmm.Protein, btmm.DNA)) for m in molecules):
        raise TypeError("Expected only Protein or DNA objects.")

    with open(filename, "w") as f:
        for molecule in molecules:
            f.write(f">{molecule.name}\n")
            f.write(f"{molecule.sequence}\n")


def save_fasta_file_from_antibody_list(
        antibodies: list[btmm.Antibody], 
        filename:str,
        concatenate:bool = False
    ) -> None:
    '''
    Save a FASTA file from a list of Antibody objects.
    '''

    if not all(isinstance(ab, btmm.Antibody) for ab in antibodies):
            raise TypeError("Expected only Antibody objects.")

    with open(filename, "w") as f:
        for antibody in antibodies:   
            if concatenate:
                f.write(f">{antibody.name}\n")
                f.write(f"{antibody.heavy_chain.sequence}||{antibody.light_chain.sequence}\n")
            else:
                f.write(f">{antibody.name} VH\n")
                f.write(f"{antibody.heavy_chain.sequence}\n")
                f.write(f">{antibody.name} VL\n")
                f.write(f"{antibody.light_chain.sequence}\n")


def save_fasta_file_from_aligned_profile(
        profile: btma.Profile,
        filename: str
) -> None:
    '''
    Save a FASTA file from a Multiple Sequence Alignment
    '''

    if not isinstance(profile, btma.Profile):
        raise TypeError("This function is only for profile output to FASTA.")

    with open(filename, "w") as f:
        for name, alignment in zip(profile.name, profile.alignment, strict=True):
            f.write(f">{name}\n")
            f.write(f"{"".join(alignment)}\n")


def prepare_sanger_fasta(file:str) -> list[btmm.Protein]:
    '''
    Takes in a FASTA file path with a single Sanger read and parses it into DNA.

    Translates the DNA in all six frames, and splits the resulting translations at stop codons.

    Filtered the peptides for sequenecs longer than 90 amino acids.

    Convert the remaining peptides to a list of Proteins and return. 
    '''
    dna = parse_fasta(file, molecule_type="dna", allow_n=True)
    if len(dna) > 1:
        raise ValueError(f"Expected a since Sanger read, not a multiple sequence FASTA file {file}.")
    if len(dna) == 0:
        raise ValueError(f"No DNA sequences found in file {file}.")
    forward_frames = list(dna[0].translate())
    reverse_frames = list(btmm.DNA("", dna[0].reverse_comp(), allow_n=True).translate())
    six_frames = forward_frames + reverse_frames
    stop_split_list = [seq.split("*") for seq in six_frames]
    flattened_stop_split_list = [item for sublist in stop_split_list for item in sublist]
    filtered_peptides = [btmm.Protein(name=f"{i}", sequence=seq, allow_sep=True) for i, seq in enumerate(flattened_stop_split_list) if len(seq) > 90]
    return filtered_peptides