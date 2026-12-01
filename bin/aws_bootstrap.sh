#!/usr/bin/env bash
# Paste this into the instance shell (Session Manager -> Connect, then `sudo su - ubuntu`).
# Deep Learning AMI already has torch and CUDA, so there is nothing heavy to install.
set -euo pipefail

cd /home/ubuntu
echo "== GPU =="; nvidia-smi --query-gpu=name,memory.total --format=csv,noheader || echo "no GPU visible"
python3 -c "import torch;print('torch',torch.__version__,'cuda',torch.cuda.is_available())"

# 1. code
[ -d a51-interfacehack ] || git clone https://github.com/gibouu/a51-interfacehack.git
cd a51-interfacehack

# 2. data — expects interactions.csv beside the repo, see the note printed below
DATA=/home/ubuntu/interactions.csv
if [ ! -f "$DATA" ]; then
  echo "MISSING $DATA — copy it up first, then re-run. Options:"
  echo "  console: S3 > upload, then  aws s3 cp s3://<bucket>/interactions.csv $DATA"
  echo "  laptop : scp -i ~/.ssh/hackathon-us-east-2.pem interactions.csv ubuntu@<ip>:$DATA"
  exit 1
fi

# 3. the only dependency the AMI may lack
python3 -c "import transformers" 2>/dev/null || pip install -q "transformers>=4.40,<5"

# 4. the two deterministic baselines, so the comparison is on identical folds
echo; echo "===== hand-built features, stdlib only ====="
python3 -I bin/benchmark_exact.py "$DATA" | tail -25

echo; echo "===== pretrained RNA-FM ====="
A51_EMB=/home/ubuntu/rnafm_emb.tsv python3 bin/pretrained.py "$DATA"

echo; echo "Embeddings cached at /home/ubuntu/rnafm_emb.tsv — reuse them, do not recompute."
echo "STOP THE INSTANCE when you are done. All instances are killed Dec 2, 17:00 CET."
