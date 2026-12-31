#!/usr/bin/env bash
set -euo pipefail
mkdir -p work/index
hisat2-build -p "${THREADS:-4}" ref/genome.fa work/index/genome
