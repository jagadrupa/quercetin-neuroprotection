set -e
export AMBERHOME=$(python -c 'import importlib.util;print(list(importlib.util.find_spec("acpype").submodule_search_locations)[0])')/amber_macos
export PATH=$AMBERHOME/bin:$PATH
for t in mouse human fish; do python topology.py $t; done
