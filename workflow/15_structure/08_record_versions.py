"""Write results/structure/VERSIONS.txt (tools, model weights, AFDB version, GPU, pip freeze). No network."""
import datetime as dt
import platform
import subprocess
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DAT, FOLDSEEK, MMSEQS, RES, TMALIGN  # noqa: E402


def run(cmd):
    return subprocess.run(cmd, capture_output=True, text=True).stdout.strip()


import torch  # noqa: E402
import transformers  # noqa: E402

W = pd.read_csv(DAT / "esmfold_weights.tsv", sep="\t").iloc[0]
AF = pd.read_csv(RES / "afdb_models.tsv", sep="\t")
af_v = sorted(set(AF.loc[AF.afdb_status == "model", "model_version"].astype(int).astype(str)))
gpu = [x for x in (DAT / "gpu_before.txt").read_text().splitlines() if x.startswith("# query:")]
tm = [x for x in run([TMALIGN, "-h"]).splitlines() if "Version" in x]
lines = [
    f"date\t{dt.date.today().isoformat()}",
    "conda_env\tadhesome-structure (clone of adhesome-tmbed + bioconda foldseek, tmalign, mmseqs2 + pip pandas, scipy, "
    "scikit-learn, matplotlib, biopython, accelerate); envs/adhesome-structure.yml, envs/adhesome-structure.explicit.txt",
    f"python\t{platform.python_version()}",
    f"esmfold_repository\t{W.repo_id}",
    f"esmfold_revision\t{W.revision}",
    f"esmfold_weight_file\t{W.weight_file}\t{W.bytes} bytes",
    f"esmfold_weight_sha256\t{W.sha256}",
    "esmfold_settings\tnum_recycles=None (library default -> config.max_recycles=4); ESM-2 trunk fp16, folding trunk fp32; "
    "batch size 1; pLDDT converted 0-1 -> 0-100",
    f"torch\t{torch.__version__}",
    f"torch_cuda\t{torch.version.cuda}",
    f"cudnn\t{torch.backends.cudnn.version()}",
    f"transformers\t{transformers.__version__}",
    f"gpu\t{gpu[0].replace('# query: ', '') if gpu else 'NA'} (name, MiB total, MiB used, MiB free, util %; before burst)",
    f"nvidia_driver\t{run(['nvidia-smi', '--query-gpu=driver_version', '--format=csv,noheader'])}",
    f"foldseek\t{run([FOLDSEEK, 'version'])}",
    f"tmalign\t{tm[0].strip(' *') if tm else 'NA'}",
    f"mmseqs2\t{run([MMSEQS, 'version'])}",
    f"alphafold_db_model_version\t{','.join(af_v)} (API https://alphafold.ebi.ac.uk/api/prediction/<ACC>, fetched "
    f"{dt.datetime.fromtimestamp(min(p.stat().st_mtime for p in (DAT / 'afdb').glob('*.pdb'))).isoformat(timespec='seconds')})",
    "pip_freeze_follows",
]
freeze = run([sys.executable, "-m", "pip", "freeze"])
(RES / "VERSIONS.txt").write_text("\n".join(lines) + "\n" + freeze + "\n")
print("\n".join(lines))
