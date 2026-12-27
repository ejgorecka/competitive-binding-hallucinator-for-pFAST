‼️pipeline.py remains under development. Please refer to the comments and docstrings for further details.
# Competitive binding hallucinator for pFAST
A computational protein design pipeline integrating *Boltz-2*, *LigandMPNN*, and *US-align* to redesign the *pFAST* fluorescent reporter tag into a small-molecule biosensor for DNP detection. **The pipeline can be adapted to other protein–ligand systems by modifying the input parameters.** 

<p align="center">
  <img src="pfast_animation.gif" width="450" alt="Animation">
  <br>
  <sub><i>Figure 1. Schematic of the competitive binding mechanism of the pFAST biosensor (engineered pFAST shown using the original reporter structure)</i></sub>
</p> 

## Environment setup  
Before running the pipeline, **ensure that a GPU is available** and that the following files are located in your working directory:  
- `env_pFAST.sh`  
- `environment.yml`  
- `env_pFAST_patching.sh`
- `pipeline.py`
  
To create and activate a compatible micromamba environment, run:  
```bash
source env_pFAST.sh
bash env_pFAST_patching.sh
```
## Run the hallucinator
To use targets other than *pFAST*, *HMBR* and *DNP*, modify the *""" Biochemical inputs """* section (lines 46-48) of `pipeline.py`.\
You can also change the output directory (line 13) or adjust the computational parameters (lines 19-20).

When ready, run:
```bash
python pipeline.py
```
