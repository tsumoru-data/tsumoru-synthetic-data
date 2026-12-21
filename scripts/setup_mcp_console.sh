#!/usr/bin/env bash
# Rebuild Posit's MCP Console (R sessions over MCP) in a fresh Ubuntu cloud container.
#
# Network hosts this needs, beyond the usual package registries:
#   packagemanager.posit.co   CRAN and Bioconductor mirror (index files)
#   rspm-sync.rstudio.com     where packagemanager.posit.co serves package files
#   releases.astral.sh        uv's Python downloads (Console's Python/SQL runtimes)
#   bioconductor.posit.co     used by Console's package resolver for Bioconductor
set -euo pipefail

export DEBIAN_FRONTEND=noninteractive

# 1. R and the build tools from docs/BUILD_FROM_SOURCE.md
apt-get update -qq
apt-get install -y -qq r-base build-essential git pkg-config \
  libcap-dev libssl-dev libcurl4-openssl-dev binutils

# 2. Rust: Console needs rustc >= 1.99 (rust-version in its Cargo.toml)
if command -v rustup >/dev/null 2>&1; then
  rustup update stable
else
  curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh -s -- -y --profile minimal
fi
export PATH="$HOME/.cargo/bin:$HOME/.local/bin:$PATH"

# 3. uv, then Console from the posit-dev repo (builds with cargo --locked)
if ! command -v uv >/dev/null 2>&1; then
  curl -LsSf https://astral.sh/uv/install.sh | sh
fi
uv tool install --force git+https://github.com/posit-dev/mcp-console

# 4. Point plain R at Posit's mirrors (bioconductor.org is not reachable here)
if ! grep -q "packagemanager.posit.co/bioconductor" /etc/R/Rprofile.site; then
  cat >> /etc/R/Rprofile.site <<'EOF'

## Posit mirrors for CRAN and Bioconductor
options(repos = c(CRAN = "https://packagemanager.posit.co/cran/latest"),
        BioC_mirror = "https://packagemanager.posit.co/bioconductor",
        BIOCONDUCTOR_CONFIG_FILE = "https://packagemanager.posit.co/bioconductor/config.yaml")
EOF
fi
Rscript -e 'if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager"); BiocManager::install(ask = FALSE, update = FALSE)'

# 5. Check the install and warm Console's caches (run from the repo root, if present)
mcp-console --version
if [ -d tsumoru-synthetic-data ]; then cd tsumoru-synthetic-data; fi
mcp-console -c 'languages=[r]' -c sandbox.profile=workspace warmup
