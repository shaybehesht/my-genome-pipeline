# Pinned environments

`environment.yml` asks for the newest compatible versions. These files name
every package exactly, down to the build, so a result can be reproduced later.

```bash
conda create -n genome-pipeline --file envs/osx-arm64.lock   # Apple Silicon Mac
conda create -n genome-pipeline --file envs/linux-64.lock    # Linux, or Windows with WSL
conda activate genome-pipeline
pip install -r envs/requirements.txt
bash scripts/08_qpadm.sh -I                                  # ADMIXTOOLS2, pinned by commit
```

To refresh them after changing `environment.yml` (without its `pip:` part,
which `requirements.txt` covers):

```bash
conda-lock lock -f environment.yml -p linux-64 -p osx-arm64 -k explicit \
  --filename-template 'envs/{platform}.lock'
```
