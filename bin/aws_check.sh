#!/usr/bin/env bash
# Is a GPU actually reachable in this AWS account, and can we run NPBIP on it?
# Run this FIRST. It writes nothing and launches nothing; it only reports.
#
#   bin/aws_check.sh [profile]        default profile: a51
set -uo pipefail
P="${1:-a51}"

hr() { printf '%s\n' "----------------------------------------------------------------"; }

echo "== identity =="
if ! aws sts get-caller-identity --profile "$P" --output text 2>&1 | head -3; then
  echo "NOT AUTHENTICATED on profile '$P'."
  echo "In AWS Workshop Studio: 'Get AWS CLI credentials', copy the block, then:"
  echo '  pbpaste | sed -E "s/^\[.*\]$/[a51]/" > ~/.aws/credentials && chmod 600 ~/.aws/credentials'
  exit 1
fi
hr

for R in us-west-2 us-east-1; do
  echo "== region $R =="

  echo "-- can we even describe EC2? --"
  aws ec2 describe-account-attributes --profile "$P" --region "$R" \
      --attribute-names supported-platforms --output text 2>&1 | head -2

  echo "-- on-demand vCPU quota for GPU families (G and VT) --"
  aws service-quotas get-service-quota --profile "$P" --region "$R" \
      --service-code ec2 --quota-code L-DB2E81BA \
      --query 'Quota.{name:QuotaName,value:Value}' --output text 2>&1 | head -2

  echo "-- on-demand vCPU quota for P family (the big ones) --"
  aws service-quotas get-service-quota --profile "$P" --region "$R" \
      --service-code ec2 --quota-code L-417A185B \
      --query 'Quota.{name:QuotaName,value:Value}' --output text 2>&1 | head -2

  echo "-- SageMaker training quota, ml.g5.2xlarge --"
  aws service-quotas list-service-quotas --profile "$P" --region "$R" \
      --service-code sagemaker --output text 2>/dev/null \
      | grep -i "g5.2xlarge.*training" | head -2 || echo "   (none visible)"
  hr
done

echo "== what this decides =="
echo "A quota of 0 for both GPU families means the sandbox cannot run NPBIP,"
echo "and no amount of scripting changes that. ESM-2 15B needs ~60 GB of"
echo "weights in fp16 on CUDA, so the smallest realistic instance is g5.12xlarge"
echo "(4x A10G, 96 GB) or p4d. If quota is 0, say so and stop."
