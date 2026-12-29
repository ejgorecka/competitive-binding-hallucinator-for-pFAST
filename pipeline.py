#!/usr/bin/env python3.11
# Combining Boltz-2, LigandMPNN and US-align requires python==3.11

import json
from pathlib import Path
import random
import re
import shutil
import subprocess

""" Directory info """

WDIR = Path(__file__).resolve().parent  # Ensure pipeline.py is saved in the working directory
OUT_DIR = WDIR / "outputs"  # Please specify the desired output folder
OUT_DIR.mkdir(parents=True, exist_ok=True)


""" Computation parameters and scoring criteria """

CYCLES = 10  # Number of hallucination cycles
PROPOSALS = 10  # Number of proposed Designs in each cycle

# The hallucination process is guided by custom scores, with higher values preferred
SCORES = {
    # Equivalent to pIC50_1 - start_pIC50_1, using the Boltz-2 conversion: pIC50 = 6 - affinity_pred_value (IC50 [M])
    "pIC50_change_lig_1": lambda design: design.start_affinity_pred_value_1
    - design.affinity_pred_value_1,
    # Equivalent to pIC50_2 - start_pIC50_2, using the Boltz-2 conversion: pIC50 = 6 - affinity_pred_value (IC50 [M])
    "pIC50_change_lig_2": lambda design: design.start_affinity_pred_value_2
    - design.affinity_pred_value_2,
    # Equivalent to pIC50_2 - pIC50_1 (favours Designs that have higher relative affinity for the explosive)
    "affinity_difference": lambda design: design.affinity_pred_value_1
    - design.affinity_pred_value_2,
    # Boltz-2-predicted pIC50 for the fluorogen, weighted by a Boltz-2 confidence metric, pTM
    "affinity_x_pred_confidence_1": lambda design: (6 - design.affinity_pred_value_1)
    * design.ptm_lig_1,
    # Boltz-2-predicted pIC50 for the explosive, weighted by a Boltz-2 confidence metric, pTM
    "affinity_x_pred_confidence_2": lambda design: (6 - design.affinity_pred_value_2)
    * design.ptm_lig_2,
    # US-align-calculated TM-score of the Design structure relative to the original pFAST structure
    "TM_score": lambda design: design.TM_score,
}


""" Biochemical inputs """
# The original pFAST sequence, change for alternative protein-ligand complexes:
START_SEQUENCE = "MEHVAFGSEDIENTLANMDDEQLDRLAFGVIQLDGDGNILLYNAAEGDITGRDPKQVIGKNFFKDVAPGTDTPEFYGKFKEGAASGNLNTMFEWTIPTSRGPTKVKVHLKKALSGDRYWVFVKRV"
LIG_1 = "S=C(NC/1=O)SC1=C/C2=CC(C)=C(C=C2)O"  # Enter a SMILES of the chosen fluorogen (or other biological ligand)
LIG_2 = "C1=CC(=C(C=C1[N+](=O)[O-])[N+](=O)[O-])O"  # Enter a SMILES of the chosen explosive (or any other ligand target to display competitive binding)


class Design:
    """Each candidate protein sequence is described by a Design object.
    This includes generation parameters, as well as performance scores"""

    # All class attributes are assigned in main()
    outdir = None
    lig_1 = None
    lig_2 = None
    start_affinity_pred_value_1 = None
    start_affinity_pred_value_2 = None
    pfast_structure_file = None

    def __init__(self, seq, cycle, number, scores):
        self.seq = seq
        self.cycle = cycle
        self.number = number
        self.results_folder = (
            Design.outdir / f"cycle_{self.cycle}" / f"number_{self.number}"
        )

        # Some inferred Boltz-2 output paths; not created until predictions are run
        self.boltz_predictions_folder = tuple(
            self.results_folder
            / f"boltz_results_ligand_{i+1}"
            / "predictions"
            / f"ligand_{i+1}"
            for i in range(2)
        )
        self.lig_structure_files = tuple(
            folder / f"ligand_{i+1}_model_0.cif"
            for i, folder in enumerate(self.boltz_predictions_folder)
        )
        self.lig_affinity_files = tuple(
            folder / f"affinity_ligand_{i+1}.json"
            for i, folder in enumerate(self.boltz_predictions_folder)
        )
        self.lig_confidence_files = tuple(
            folder / f"confidence_ligand_{i+1}_model_0.json"
            for i, folder in enumerate(self.boltz_predictions_folder)
        )

        # Design scores are initialized to None
        for name in scores:
            setattr(self, name, None)

    # Boltz-2 and US-align metrics are assigned and used to calculate the Design scores
    def assign_scores(self, affinity_pred_values, ptms, scores):
        for name, value in (affinity_pred_values | ptms).items():
            setattr(self, name, value)
        self.TM_score = calc_TM_score(
            self.lig_structure_files[0], Design.pfast_structure_file
        )

        for name, score in scores.items():
            setattr(self, name, score(self))


# LigandMPNN sequence redesign functions
def simply_mutate(sequence):
    """Randomly mutates the input sequence; A PLACEHOLDER FUNCTION
    used for script development before LigandMPNN is implemented"""

    aa_list = [
        "A", "C", "D", "E", "F", "G", "H", "I", "K", "L",
        "M", "N", "P", "Q", "R", "S", "T", "V", "W", "Y",
    ]
    sequence_proposal = []

    # Each amino acid has a 50% chance of being randomly resampled
    for aa in sequence:
        if random.choice((True, False)):
            sequence_proposal.append(random.choice(aa_list))
        else:
            sequence_proposal.append(aa)

    sequence_proposal = " ".join(sequence_proposal).replace(" ", "")

    return sequence_proposal


"""LigandMPNN functions will be written here"""


# Functions to support Boltz-2 predictions
def clear_dir(folder):
    """Ensures that a folder contains only yaml files"""

    for item in Path(folder).iterdir():
        if (
            item.is_file()
            and not item.name.startswith(".")
            and (item.name.endswith(".yaml") or item.name.endswith(".yml"))
        ):
            continue
        elif item.is_dir():
            shutil.rmtree(item)
        else:
            item.unlink()


def generate_yaml(sequence, ligand, n):
    """Generates a YAML specification string for the write_yaml() function"""

    indent = "    "
    spec = f"sequences:\n{indent}- protein:\n{indent*2}id: A\n{indent*2}sequence: {sequence}\n"
    spec += f"{indent}- ligand:\n{indent*2}id: lig_{n}\n{indent*2}smiles: '{ligand}'\n"
    spec += f"properties:\n{indent}- affinity:\n{indent*2}binder: lig_{n}"

    return spec


def write_yaml(yaml_folder, sequence, ligand, n):
    """Writes a yaml file created with generate_yaml() into the yaml_folder"""

    yaml_folder.mkdir(parents=True, exist_ok=True)
    # Hidden folders, such as .ipynb_checkpoints/ generated by JupyterLab, are removed to prevent Boltz-2 errors
    clear_dir(yaml_folder)

    with open(yaml_folder / f"ligand_{n}.yaml", "w") as file:
        file.write(generate_yaml(sequence=sequence, ligand=ligand, n=n))


def run_boltz(boltz_path, boltz_dir):
    """Runs Boltz-2 structure and affinity predictions based on the yaml input"""

    # Although very slow, Boltz-2 can be run on CPUs by adding the --accelerator cpu flag
    command = f"boltz predict {boltz_path} --use_msa_server --out_dir {boltz_dir}"
    subprocess.run(command.split(), check=True)


# Functions to support structure alignment with US-align
def calc_TM_score(input_file, ref_file):
    """Computes the TM-score of the input structure against a reference structure (here, the original pFAST) using US-align."""

    command = f"USalign {input_file} {ref_file}"
    USalign_output = subprocess.run(
        command.split(), capture_output=True, text=True, check=True
    )

    match = re.search(
        r"TM-score=\s+(?P<TMscore>\d+\.\d+)\s+\(normalized by length of Structure_2:.*",
        USalign_output.stdout,
    )
    return float(match.group("TMscore"))


# Functions for scoring and ranking
def get_boltz_scores(design):
    """Extracts Boltz-2 affinity_pred_value and ptm metrics from completed predictions"""

    # In cycle_0, predicted affinities are assigned to Design class attributes
    if design.cycle == 0:
        for i, file in enumerate(design.lig_affinity_files):
            with open(file, "r") as f:
                affinity = json.load(f)
                setattr(
                    Design,
                    f"start_affinity_pred_value_{i+1}",
                    affinity["affinity_pred_value"],
                )

        Design.pfast_structure_file = design.lig_structure_files[0]

    # In redesign cycles, Boltz-2 affinity_pred_value and ptm metrics are extracted
    else:
        affinity_pred_values = {}
        for i, file in enumerate(design.lig_affinity_files):
            with open(file, "r") as f:
                affinity = json.load(f)
                affinity_pred_values[f"affinity_pred_value_{i+1}"] = affinity[
                    "affinity_pred_value"
                ]

        ptms = {}
        for i, file in enumerate(design.lig_confidence_files):
            with open(file, "r") as f:
                confidence = json.load(f)
                ptms[f"ptm_lig_{i+1}"] = confidence["ptm"]

        return affinity_pred_values, ptms


def make_ranking_file(seq_proposals, working_design, cycle_path, scores):
    """Writes the scores of all sequence proposals and the working design 
    to the cycle's scores file"""

    with open(cycle_path / "scores.txt", "a") as f:
        for proposal in seq_proposals:
            f.write(f"Design number {proposal.number}\n")
            for score in scores:
                f.write(f"\t{score}: {getattr(proposal, score)}\n")
            f.write("\n")
        f.write(f"Working design, number {working_design.number} from cycle {working_design.cycle}\n")
        for score in scores:
            f.write(f"\t{score}: {getattr(working_design, score, None)}\n")      


def threshold_check(seq):
    """Checks whether the sequence meets the redesign threshold based on its pIC50_change scores"""

    # To pass the threshold the sequence needs to display equal or improved predicted affinity 
    # for both ligands, relative to the original input sequence
    if seq.pIC50_change_lig_1 >= 0 and seq.pIC50_change_lig_2 >= 0:
        return True


def rank(seq_proposals, working_design, scores):
    """Ranks sequence proposals that pass the threshold_check() using the Borda count method, 
    with the working design included unless it's the original input sequence"""

    # Proposals that pass the redesign threshold are selected, and their Borda points are initialized to 0
    to_rank = [proposal for proposal in seq_proposals if threshold_check(proposal)]
    # The working design is included in the ranking unless it's the original input sequence
    if working_design.cycle != 0:
        to_rank.append(working_design)
    ranking = {proposal: 0 for proposal in to_rank}


    for score in scores:
        # For each criterion, designs are mapped to their scores and sorted in descending order
        design_scores = {proposal: getattr(proposal, score) for proposal in to_rank}
        design_scores_sorted = {
            key: value
            for key, value in sorted(
                design_scores.items(), reverse=True, key=lambda x: x[1]
            )
        }
        # More Borda points are awarded to designs with higher scores
        for i, design in enumerate(design_scores_sorted.keys()):
            ranking[design] += len(to_rank) - i

    # Designs are ranked in descending order of accumulated Borda points
    ranking = {
        key: value
        for key, value in sorted(ranking.items(), reverse=True, key=lambda x: x[1])
    }
    best_designs = list(ranking.keys())

    if best_designs:
        return best_designs
    else:
        # If no proposal passes the redesign threshold, the working design is retained
        return [working_design]


# The competitive binding hallucinator!
def main(outdir=OUT_DIR, cycles=CYCLES, proposals=PROPOSALS, scores=SCORES, input_sequence=START_SEQUENCE, lig_1=LIG_1,
    lig_2=LIG_2,):
    """Redesigns the input protein sequence (by default, the pFAST tag) using 
    LigandMPNN, Boltz-2, US-align, and custom scoring and ranking functions.

    The hallucinator aims to improve the predicted affinity for both
    ligands, prioritizing the inhibitor (lig_2) over the fluorogen (lig_1),
    while preserving the original protein fold"""

    # Some of the Design class attributes are assigned
    Design.outdir = outdir
    Design.lig_1 = lig_1
    Design.lig_2 = lig_2

    # The initial design (unmodified pFAST) and its directory are created
    start_path = outdir / "cycle_0"
    start_path.mkdir(parents=True, exist_ok=True)
    start_design = Design(input_sequence, cycle=0, number=0, scores=scores)
    working_design = start_design

    # A YAML specification is created for each ligand
    yaml_folder = start_path / "yamls"
    for i, lig in enumerate((lig_1, lig_2)):
        write_yaml(yaml_folder, input_sequence, lig, i + 1)

    # Boltz-2 predictions are run for each ligand
    for path in sorted(yaml_folder.glob("*.yaml")):
        boltz_dir = start_design.results_folder
        boltz_dir.mkdir(parents=True, exist_ok=True)
        run_boltz(path, boltz_dir)

    # The remaining Design class attributes are assigned based on the Boltz-2 predictions
    get_boltz_scores(start_design)
    
    # The hallucination (redesign) cycles 
    for cycle in range(1, cycles + 1):

        # A separate cycle subfolder is created
        cycle_path = outdir / f"cycle_{cycle}"
        cycle_path.mkdir(parents=True, exist_ok=True)

        """LigandMPNN redesign block will be written here"""

        # !! Ultimately, simply_mutate() will be replaced with LigandMPNN functions
        ligandMPNN_seqs = [simply_mutate(working_design.seq) for _ in range(proposals)]

        # Duplicate sequence proposals are replaced to ensure all proposed designs are unique
        while len(set(ligandMPNN_seqs)) != proposals:
            n = proposals - len(set(ligandMPNN_seqs))
            for _ in range(n):
                ligandMPNN_seqs = list(set(ligandMPNN_seqs))
                ligandMPNN_seqs.append(simply_mutate(working_design.seq))

        # Design proposals are generated based on the working_design 
        design_proposals = [
            Design(ligandMPNN_seqs[n], cycle, n + 1, scores) for n in range(proposals)
        ]

        for design in design_proposals:
            # A separate YAML folder containing specifications for both ligands is created
            yaml_folder = cycle_path / f"yamls_{design.number}"
            for i, lig in enumerate((lig_1, lig_2)):
                write_yaml(yaml_folder, design.seq, lig, i + 1)

            # Boltz-2 predictions are run for each ligand
            for path in sorted(yaml_folder.glob("*.yaml")):
                boltz_dir = design.results_folder
                boltz_dir.mkdir(parents=True, exist_ok=True)
                run_boltz(path, boltz_dir)

            # Design scores are calculated using Boltz-2 structure and affinity predictions
            # and US-align structure alignment
            affinity_pred_values, ptms = get_boltz_scores(design)
            design.assign_scores(affinity_pred_values, ptms, scores)

        # Design scores are saved to scores.txt; proposals are ranked using the Borda count method
        make_ranking_file(design_proposals, working_design, cycle_path, scores)
        best_design = rank(design_proposals, working_design, scores)[0]

        # The outcome of the hallucination cycle is written into redesign_outcome.txt
        if best_design.seq == working_design.seq:
            with open(cycle_path / "redesign_outcome.txt", "a") as f:
                if cycle == cycles:
                    f.write(
                        f"No improvements found, the hallucinator ends with the sequence design: {working_design.seq}\nThis design is proposal {working_design.number} from cycle {working_design.cycle}"
                    )
                else:
                    f.write(
                        f"No improvements found, continuing with the previous best design: {working_design.seq}"
                    )

        # The top-ranked proposal is assigned as the new working design for the next cycle
        else:
            with open(cycle_path / "redesign_outcome.txt", "a") as f:
                if cycle == cycles:
                    f.write(
                        f"New best design found, the hallucinator ends with the sequence design: {best_design.seq}\nThis design is proposal {best_design.number} from the final cycle, {best_design.cycle}"
                    )
                else:
                    f.write(
                        f"New best design found, continuing with the sequence number {best_design.number}: {best_design.seq}"
                    )
            working_design = best_design


if __name__ == "__main__":
    main()
