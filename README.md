# Competitive binding hallucinator for pFAST
A computational protein design pipeline integrating *Boltz-2*, *LigandMPNN*, and *US-align* to redesign the *pFAST* fluorescent reporter tag into a small-molecule biosensor for DNP detection. \
\
**The pipeline can be adapted to other protein–ligand systems by modifying the input parameters.**  
<video src:"https://youtu.be/dl-lwYIAlU8" width="320" height="240" controls></video>
  
## Environment setup  
Before running the pipeline, ensure that the following files are located in your home directory:  
- `env_pFAST.sh`  
- `environment.yml`  
- `env_pFAST_patching.sh`  
  
To create and activate a compatible micromamba environment, run:  
```bash
source env_pFAST.sh
bash env_pFAST_patching.sh
```
