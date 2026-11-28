from ..models import alignments as btma
from ..models import molecules as btmm
from .. import buttle_rust as btrust
from .. import multiple_alignment as btmsa
from .. import validation as btv
from math import inf
from operator import itemgetter



def align_to_profile(reference: btma.Profile, query_seq: btmm.Protein, backend:str="rust") -> tuple[float, str]:
    '''
    Dispatcher function for the alignment algorithm, which takes in the reference profile and the query peptide.

    Using either the Rust or Python backends, aligns the peptide to the profile.

    Returns the highest alignment score, and the resulting aligned peptide.
    '''
    if backend == "rust":
        max_ref_length = max(len(seq) for seq in reference.alignment)
        btv.check_alignment_size(max_ref_length, len(query_seq.sequence), backend="rust")
        score, sequence = btrust._merge_local(
            left_names=reference.name,
            left_sequences=["".join(seq) for seq in reference.alignment],
            right_names=[query_seq.name],
            right_sequences=[query_seq.sequence],
            gap_open=-10,
            gap_extend=-3    
        )
        return score, sequence

    elif backend == "python":
        max_ref_length = max(len(seq) for seq in reference.alignment)
        btv.check_alignment_size(max_ref_length, len(query_seq.sequence), backend="python")
        query_profile = btma.Profile(
            name=[query_seq.name], 
            alignment=[list(query_seq.sequence)], 
            molecule_type="protein"
        )
        score, sequence =  _merge_local(
            left=reference, 
            right=query_profile, 
            gap_open=-10, 
            gap_extend=-3
        )
        return score, sequence

    else:
         raise ValueError(f"Unknown alignment backend: {backend}")



def _local_msa_backtrack(
        left:btma.Profile, 
        right:btma.Profile, 
        score_diag:dict[tuple[int, int], tuple[float, str]],
        score_vert:dict[tuple[int, int], tuple[float, str]],
        score_hori:dict[tuple[int, int], tuple[float, str]],
        i:int, 
        j:int,
        direction:str
    ) -> str:
    '''
    Private function for local multiple sequence backtracking, exclusively used for aligning an antibody reference profile with a query sequence.
    '''

    #Initialize the final_profile
    total_sequences = len(left.alignment)+len(right.alignment)
    final_profile = btma.Profile(name=left.name + right.name, alignment=[[] for _ in range(total_sequences)], molecule_type="protein")

    predecessor = direction

    #Base case
    while i > 0:

        if predecessor == "diag":
            predecessor = score_diag[i, j][1]
            for z, alignment in enumerate(left.alignment):
                final_profile.alignment[z].append(alignment[i])
            for z, alignment in enumerate(right.alignment):
                final_profile.alignment[len(left.alignment) + z].append(alignment[j])
            i -= 1
            j -= 1

        elif predecessor == "hori":
            predecessor = score_hori[i, j][1]
            for z, alignment in enumerate(left.alignment):
                final_profile.alignment[z].append("-")
            for z, alignment in enumerate(right.alignment):
                final_profile.alignment[len(left.alignment) + z].append(alignment[j])
            j -= 1

        else:
            predecessor = score_vert[i, j][1]
            for z, alignment in enumerate(left.alignment):
                final_profile.alignment[z].append(alignment[i])
            for z, alignment in enumerate(right.alignment):
                final_profile.alignment[len(left.alignment) + z].append("-")
            i -= 1

    for alignment in final_profile.alignment:
        alignment.reverse()

    return "".join(final_profile.alignment[-1]).replace("-", "")


def _merge_local(
        left: btma.Profile,
        right: btma.Profile,
        gap_open: int,
        gap_extend: int,
    ) -> btma.Profile | float:
    '''
    Private function for merging two Profiles, exclusively used for aligning an antibody reference profile with a query sequence.
    '''
    
    left = btma.Profile(name=left.name, alignment=[[" ", *row] for row in left.alignment], molecule_type="protein")
    right = btma.Profile(name=right.name, alignment=[[" ", *row] for row in right.alignment], molecule_type="protein")
    left_profiles = left.alignment
    right_profiles = right.alignment
    left_length = len(left_profiles[0])
    right_length = len(right_profiles[0])

    score_diag = {}
    score_hori = {}
    score_vert = {}

    # Initialize the affine gap scoring matrices
    score_diag[0, 0] = (0, "start")
    score_hori[0, 0] = (-inf, "impossible")
    score_vert[0, 0] = (-inf, "impossible")

    # Top row scores
    for j in range(1, right_length):
        score_diag[0, j] = (-inf, "impossible")
        score_vert[0, j] = (-inf, "impossible")
        score_hori[0, j] = (0, "diag" if j == 1 else "hori")

    # First column scores
    for i in range(1, left_length):
        score_diag[i, 0] = (-inf, "impossible")
        score_hori[i, 0] = (-inf, "impossible")
        score_vert[i, 0] = (gap_open + (i-1) * gap_extend, "diag" if i == 1 else "vert")

    # Interior scores
    # Iterate over the length of profile 1
    for i in range(1, left_length):
        left_column = [profile[i] for profile in left_profiles]

        # Iterate over the length of profile 2
        for j in range(1, right_length):
            right_column = [profile[j] for profile in right_profiles]

            # Current pair is a residue column vs residue column
            score = btmsa._msa_sigma_protein(left_column, right_column)
            score_diag[i, j] = max(
                (score_diag[i - 1, j - 1][0] + score, "diag"),
                (score_hori[i - 1, j - 1][0] + score, "hori"),
                (score_vert[i - 1, j - 1][0] + score, "vert"),
                key = itemgetter(0)
            )

            # Current pair is a gap column in profile 2
            score_vert[i, j] = max(
                (score_diag[i - 1, j][0] + gap_open, "diag"),
                (score_vert[i - 1, j][0] + gap_extend, "vert"),
                key = itemgetter(0)
            )

            # Current pair is a gap column in profile 1
            score_hori[i, j] = max(
                (score_diag[i, j-1][0] + gap_open, "diag"),
                (score_hori[i, j-1][0] + gap_extend, "hori"),
                key = itemgetter(0)
            )

    best_j = right_length-1
    best_score = -inf
    direction = ""
    for matrix, name in (
        (score_diag, "diag"),
        (score_hori, "hori"),
        (score_vert, "vert"),
    ):
        for j in range(right_length):
            new_score = matrix[left_length - 1, j][0]

            if new_score > best_score:
                best_j = j
                best_score = new_score
                direction = name
   
    potential = _local_msa_backtrack(left, right, score_diag, score_vert, score_hori, left_length-1, best_j, direction)

    return (best_score, potential)