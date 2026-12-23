# Sourced by submit_ozstar.sh and fetch_ozstar.sh: settings (ozstar.conf) and ssh.
#
# Each script opens a single ssh connection. In addition, the connection is shared
# (OpenSSH ControlMaster): the first command authenticates, the following ones within
# OZSTAR_PERSIST (default 30 minutes) reuse it without a new two-factor
# authentication. OZSTAR_PERSIST=no disables the sharing.

script_dir=$(cd "$(dirname "$0")" && pwd)
conf=$script_dir/ozstar.conf
[ -f "$conf" ] || { echo "ERROR: $conf not found (copy ozstar.conf.example)" ; exit 1 ; }
# shellcheck source=/dev/null
source "$conf"

ssh_opts=()
if [ "${OZSTAR_PERSIST:-30m}" != no ]; then
    mkdir -p "$HOME/.ssh/cm"
    chmod 700 "$HOME/.ssh/cm"
    ssh_opts=(-o ControlMaster=auto -o "ControlPath=$HOME/.ssh/cm/%C" -o "ControlPersist=${OZSTAR_PERSIST:-30m}")
fi

ozssh() { ssh "${ssh_opts[@]}" "$OZSTAR_HOST" "$@" ; }
