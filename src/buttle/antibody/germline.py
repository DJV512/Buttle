from .. import buttle_rust as btrust
from .. import pairwise as btpa
from .. import fasta as btf
from .. import validation as btv
from ..models import molecules as btmm
from importlib.resources import files

def assign_germline(molecule: btmm.Protein | btmm.DNA, species:str, gene_segments:list, backend:str = "rust"):
    molecule_type =  type(molecule)
    reference_dir = files("buttle").joinpath("data", "antibody_germlines", species, molecule_type.__name__.lower())

    results_dict = {}
    for segment in gene_segments:
        if molecule_type == btmm.Protein:
            germlines = btf.parse_fasta(str(reference_dir / f"IG{segment}.fasta"), stop_action="exclude")
        elif molecule_type == btmm.DNA:
            germlines = btf.parse_fasta(str(reference_dir / f"IG{segment}.fasta"))
        else:
            raise ValueError(f"Unsupported molecule type {molecule_type}.")

        results = {}

        if backend == "rust":
            for germline in germlines:

                if segment.endswith("J"):
                    query_sequence = molecule.sequence[-len(germline.sequence):]
                else:
                    query_sequence = molecule.sequence

                if isinstance(molecule, btmm.DNA):
                    query_molecule = btmm.DNA(molecule.name, query_sequence, allow_n=True)
                else:
                    query_molecule = btmm.Protein(molecule.name, query_sequence)

                btv.check_alignment_size(len(query_molecule.sequence), len(germline.sequence), backend="rust")
                align1, align2 = btrust._align(seq1 = query_molecule.sequence, seq2 = germline.sequence, molecule_type=molecule_type.__name__.lower())
                identities = sum(1 for aa1, aa2 in zip(align1, align2, strict=True) if aa1==aa2)
                percent_identity = 100*(identities/len(germline.sequence))
                results[germline.name] = {"percent_identity":percent_identity, "identities": identities, "germ_seq": germline.sequence, "align1": list(align1), "align2": list(align2)} 


        elif backend == "python":
            for germline in germlines:

                if segment.endswith("J"):
                    query_sequence = molecule.sequence[-len(germline.sequence):]
                else:
                    query_sequence = molecule.sequence

                if isinstance(molecule, btmm.DNA):
                    query_molecule = btmm.DNA(molecule.name, query_sequence, allow_n=True)
                else:
                    query_molecule = btmm.Protein(molecule.name, query_sequence)

                align1, align2 = btpa.pairwise_align(molecule1 = query_molecule, molecule2 = germline)
                identities = sum(1 for aa1, aa2 in zip(align1, align2, strict=True) if aa1==aa2)
                percent_identity = 100*(identities/len(germline.sequence))
                results[germline.name] = {"percent_identity":percent_identity, "identities": identities, "germ_seq": germline.sequence, "align1": align1, "align2": align2} 

        else:
            raise ValueError(f"Unsupported backend {backend}.")

        top_five = (sorted(results.items(), key=lambda item: item[1]["percent_identity"], reverse=True))[:5]
        results_dict[segment] = top_five

    return results_dict
