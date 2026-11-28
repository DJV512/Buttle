from dataclasses import dataclass, asdict
from . import molecules as btmm
from collections import Counter
import json

@dataclass
class AlignedPair:
    sequence1: btmm.Protein | btmm.DNA
    sequence2: btmm.Protein | btmm.DNA
    align1: list[str]
    align2: list[str]
    distance: float


@dataclass
class Cluster:
    id: str
    name: str
    left: btmm.Protein | btmm.DNA | Cluster
    right: btmm.Protein | btmm.DNA | Cluster
    members: list[btmm.Protein] | list[btmm.DNA]

    def __str__(self):
        members = ", ".join(member.name for member in self.members)
        return f"Cluster(name={self.name}, left={self.left}, right={self.right}, members={members})"


    def swap_nodes(self) -> None:
        left_node = self.left
        right_node = self.right
        self.left = right_node
        self.right = left_node

    def print_tree(self) -> None:
        """
        Print the guide tree using Unicode box-drawing characters.
        """
        print("root")
        self._print_children("")


    def _print_children(self, prefix: str) -> None:
        """
        Recursively print the left and right children of a cluster.
        """
        for child, is_last in ((self.left, False), (self.right, True)):
            connector = "└── " if is_last else "├── "
            label = "*" if isinstance(child, Cluster) else child.name

            print(f"{prefix}{connector}{label}")

            if isinstance(child, Cluster):
                extension = "    " if is_last else "│   "
                child._print_children(prefix + extension)


    
@dataclass
class Profile:
    name: list[str]
    alignment: list[list[str]]
    molecule_type: str 

    def __str__(self) -> str:
        text = ""
        for name, align in zip(self.name, self.alignment):
            text += f"{name}, {align}\n"

        return text

    def __len__(self) -> int:
        return len(self.name)


    def __getitem__(self, key) -> tuple[str, list[str]]:
        return [self.name[key], self.alignment[key]]


    def to_json(self, path: str) -> None:
        with open(path, "w") as f:
            data = asdict(self)
            data["alignment"] = ["".join(seq) for seq in self.alignment]
            json.dump(data, f, indent=2)


    @classmethod
    def from_json(cls, path: str) -> Profile:
        with open(path) as f:
            data = json.load(f)
        data["alignment"] = [list(seq) for seq in data["alignment"]]
        return cls(**data)


    def add_consensus(self):
        consensus = []
        
        aligned_length = len(self.alignment[0])
    
        for i in range(aligned_length):
            residues = []
            for alignment in self.alignment:
                residues.append(alignment[i])
            count = Counter(residues)
            consensus.append(count.most_common(1)[0][0])
    
        self.name.append("Consensus")
        self.alignment.append(consensus)



@dataclass
class ParsedProfile:
    name: list[str]
    alignment: list[list[tuple[str, str]]]