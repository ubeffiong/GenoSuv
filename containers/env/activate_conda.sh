# Sourced by every non-interactive bash in the extras images (BASH_ENV): conda tools such as quarto need their activate.d variables.
for f in /opt/conda/etc/conda/activate.d/*.sh; do [ -r "$f" ] && . "$f"; done
