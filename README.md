<p align="center">
  <img width="190" src="misc/Plmcecs.png">
  <br>
  Probabilistic Linear Model for Context Essentiality determination from CRISPR Screens
  <br><br>
</p>

## Things to fix

## nextflow
### Make scripts in `bin` folder executable
```
chmod +x script.py
```
### Usage
Run like:
```
nextflow run workflow.nf
```
to resume:
```
nextflow run workflow.nf -resume
```
to create a report
```
nextflow run workflow.nf -with-report report.html
```
to create DAG
```
nextflow run workflow.nf -with-dag flowchart.png
```
![Nextflow DAG](flowchart.png)

## Run from PLMCECS model outputs
```
nextflow run workflow_analysis.nf \
    --plmcecs_dir output/processed_data/PLMCECS_files/clinpathogenic_10nclns \
    --harmonised_dir output/processed_data/harmonised_cell_line_datasets \
    --cd_definition clinpathogenic \
    --thr_ncln 10
```
## Singularity images
If you can't create the image locally on your computer, you can build a docker image using the docker files, then uploading them to the dockerhub and then pulling them with singularity e.g. on your cluster. I achieved this with the following commands:
1. Build docker image locally
```
docker build -f R_4_4_0_tidyverse.dockerfile -t r_tidy:4.4.0 .
```
If your local machine has a different processor architecture than your cluster you need to specify the correct architecture:
```
docker buildx build --platform linux/amd64 -f R_4_4_0_tidyverse.dockerfile -t phweide/r_tidy:latest --push
```
2. Deposit image on dockerhub (Remember to login via `docker login`)
```
docker tag r_tidy:4.4.0 <yourdockerhubusername>/r_tidy:4.4.0
docker push <yourdockerhubusername>/r_tidy:4.4.0
```
3. Go to cluster and pull and convert the docker image to singularity SIF image
```
< load singularity module >
singularity build r_tidy.sif docker://<yourdockerhubusername>/r_tidy:4.4.0
```

### Use a singularity image to run pyro on a GPU cluster
1. Check which cuda versions are supported on your GPU:
- `nvidia-smi`: this outputs the maximum CUDA version
- `/usr/local/cuda/bin/nvcc --version`: outputs the actually installed version if no other cuda systems are installed in other paths
- check which cuda versions are supported by pytorch: https://pytorch.org/get-started/locally/ 
2. In the `env/python_pyro.dockerfile` replace the first line `FROM nvidia/cuda:12.1.1-cudnn8-devel-ubuntu20.04` with the appropriate cuda version. Make sure to check that this version is compatible with pytorch and exists on the `nvidia` dockerhub
- in my case my cluster has CUDA 12.2 installed, but I could only find a pytorch version for CUDA 12.1. This still worked as 12.2 seems to still support packages built for 12.1
3. Built the docker image, push to dockerhub and pull as singularity image as described above.

## PLMCECS outputs
If you just run the full workflow the PLMCECS outputs get automatically analysed as desribed in the paper. If you want to interact with the PLMCECS fits directly, navigate to the XXX folder after running the nextflow script. This folder contains raw outputs from running PLMCECS. Process `run_PLMCECS` runs PLMCECS on the given essentiality data and selected features.
- `fitted_model.pt` saves the state of PLMCECS after the selected number of steps of fitting. Load this to either run the fitting longer or investigate specifics of the model state. The model can be loaded like so
```
import torch
from pyro.infer import Predictive
model_load = torch.load('fitted_model.pt')
# sample from the posteriors
trace_load_pred = Predictive(model_load['model'], guide=model_load['guide'], num_samples=1000)(None)
trace_load_pred = {i: j.detach().cpu().numpy() for i, j in trace_load_pred.items()}
```
- `loss_list.txt` contains the loss values over the course of the selected number of fitting steps
- `README.txt` contains the model parameters and settings used to fit PLMCECS to the given data