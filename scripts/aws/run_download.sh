#!/usr/bin/env bash
# Download the public training data on an EC2 instance and copy it to your bucket.
#
#   ./run_download.sh s3://YOUR-BUCKET/powergrid/raw              # default datasets
#   ./run_download.sh s3://YOUR-BUCKET/powergrid/raw caiso cems   # only these
#   SINCE=2002 ./run_download.sh s3://YOUR-BUCKET/powergrid/raw   # earlier New York data
#   DRY_RUN=1 ./run_download.sh s3://YOUR-BUCKET/powergrid/raw    # counts and sizes only
#
# Setup:
#   Instance  a small one, e.g. c7i.large. The work is network and disk, so do not
#             use the c8a.48xlarge for it.
#   Region    us-west-2 is closest to the largest files (PUDL).
#   Disk      60 GB or more. Set DATA_DIR if the data disk is mounted elsewhere.
#   IAM role  s3:ListBucket on the bucket; s3:PutObject and s3:GetObject on the prefix.
#             Use an instance role; do not copy access keys onto the machine.
#   Software  python3 3.9+ and AWS CLI, both present on Amazon Linux 2023.
#
# This script creates no AWS resources and does not stop the instance.
# You pay for the instance and disk until you stop and delete them.
# Rerunning resumes: finished files are skipped, and only changes are uploaded.
set -euo pipefail

usage() { sed -n '2,7p' "$0" | sed 's/^# \{0,1\}//'; exit 2; }
[[ "${1:-}" =~ ^s3://[^/]+/.+ ]] || usage   # require a prefix, never a bare bucket
dest="${1%/}"; shift

root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
data="${DATA_DIR:-$root/data/raw}"
args=(--out "$data")
[[ $# -gt 0 ]] && args+=(--only "$@")
[[ -n "${SINCE:-}" ]] && args+=(--since "$SINCE")

python3 -c 'import sys; sys.exit(sys.version_info < (3, 9))' || { echo "python3 3.9 or later is required" >&2; exit 1; }

if [[ -n "${DRY_RUN:-}" ]]; then
  exec python3 "$root/python/pgfit/download_us.py" "${args[@]}" --dry-run
fi

# Find permission problems now, not after the download.
mkdir -p "$data"
probe="$dest/.write-test"
echo ok | aws s3 cp - "$probe" --only-show-errors || { echo "cannot write to $dest" >&2; exit 1; }
aws s3 rm "$probe" --only-show-errors || echo "note: no delete permission, $probe was left behind" >&2

# Earlier files make a rerun on a fresh instance resume instead of starting over.
aws s3 sync "$dest" "$data" --only-show-errors --exclude ".write-test"

status=0
python3 "$root/python/pgfit/download_us.py" "${args[@]}" || status=$?

# Upload whatever succeeded, even if one source failed. Never deletes in the bucket.
aws s3 sync "$data" "$dest" --only-show-errors --exclude "*.part"
echo "uploaded to $dest"
[[ $status -eq 0 ]] || echo "some files failed (exit $status); see manifest.json, then rerun" >&2
exit "$status"
