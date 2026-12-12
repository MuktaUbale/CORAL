#!/usr/bin/env bash
set -euo pipefail

# File-backed runs (synthetic data, the simulator) need no database wallet.
if [ "$(printf '%s' "${CORAL_DATA_SOURCE:-oracle}" | tr '[:upper:]' '[:lower:]')" = "file" ]; then
    echo "[entrypoint] CORAL_DATA_SOURCE=file: skipping Oracle wallet assembly"
    exec "$@"
fi

# Directory where OCI mounts the config files (read-only)
CONFIG_DIR="${CONFIG_DIR:-/mnt/config}"
# Writable wallet dir the app / Oracle client will read from
WALLET_DIR="${WALLET_DIR:-/home/shiny/coral/wallet}"

echo "[entrypoint] assembling wallet in ${WALLET_DIR} from ${CONFIG_DIR}"
mkdir -p "${WALLET_DIR}"

# --- text .ora files: copy straight over -----------------------------------
for f in tnsnames.ora sqlnet.ora; do
    if [ -f "${CONFIG_DIR}/${f}" ]; then
        cp "${CONFIG_DIR}/${f}" "${WALLET_DIR}/${f}"
        echo "[entrypoint] copied ${f}"
    fi
done

# --- cwallet.sso: decode from base64 ---------------------------------------
# Accept either cwallet.sso.b64 or cwallet.sso.base64 as the source name.
SSO_B64=""
for cand in "${CONFIG_DIR}/cwallet.sso.b64" "${CONFIG_DIR}/cwallet.sso.base64"; do
    [ -f "${cand}" ] && SSO_B64="${cand}" && break
done

if [ -n "${SSO_B64}" ]; then
    echo "[entrypoint] decoding ${SSO_B64} -> ${WALLET_DIR}/cwallet.sso"
    # -d decode; tr strips any whitespace/newlines the console may have added
    tr -d '[:space:]' < "${SSO_B64}" | base64 -d > "${WALLET_DIR}/cwallet.sso"
else
    echo "[entrypoint] ERROR: no base64 SSO file found in ${CONFIG_DIR} (expected cwallet.sso.b64)." >&2
    exit 1
fi

# --- force sqlnet.ora to point at the wallet dir ---------------------------
cat > "${WALLET_DIR}/sqlnet.ora" <<EOF
WALLET_LOCATION = (SOURCE = (METHOD = FILE) (METHOD_DATA = (DIRECTORY="${WALLET_DIR}")))
SSL_SERVER_DN_MATCH=yes
EOF

# --- permissions: ensure the shiny user can read everything ----------------
chmod 640 "${WALLET_DIR}"/* 2>/dev/null || true

echo "[entrypoint] wallet ready:"
ls -la "${WALLET_DIR}"

# validation checks
[ -f "${WALLET_DIR}/tnsnames.ora" ] || { echo "[entrypoint] ERROR: tnsnames.ora missing" >&2; exit 1; }
[ -s "${WALLET_DIR}/cwallet.sso" ]  || { echo "[entrypoint] ERROR: cwallet.sso empty/missing after decode" >&2; exit 1; }

exec "$@"