# Competitive binding hallucinator for pFAST
A computational protein design pipeline integrating *Boltz-2*, *LigandMPNN*, and *US-align* to redesign the *pFAST* fluorescent reporter tag into a small-molecule biosensor for DNP detection. \
\
**The pipeline can be adapted to other protein–ligand systems by modifying the input parameters.**  
  
## Environment setup  
Before running the pipeline, ensure that the following files are located in your home directory:  
- `env_pFAST.sh`  
- `environment.yml`  
- `env_pFAST_patching.sh`  
  
To create a compatible micromamba environment, run the following commands from your home directory:  
```bash
source env_pFAST.sh
bash env_pFAST_patching.sh
```
