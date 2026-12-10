#!/bin/zsh
# Rebuild figures/v10 (the current main-figure set). Recovered on 2026-11-23 from the session that made v10 on 2026-11-18,
# where it lived in a temporary folder. It copies the v9 panels, re-renders the three corrected panel scripts with the
# SF palette (palettes8.json) and composes all six figures (figtaste layout engine). Expect "0 text issues" for each figure.
cd /Volumes/ResearchData/Claude/donoraudit/scripts/v6 || exit 1
export PAL=SF FK_OUT=/Volumes/ResearchData/Claude/donoraudit/figures/v10
mkdir -p $FK_OUT; rsync -a ../../figures/v9/panels/ $FK_OUT/panels/
for s in f2.py p2.py f3v7.py; do python3 $s > /dev/null 2>/tmp/v10_$s.err || { echo "FAILED $s"; tail -3 /tmp/v10_$s.err; }; done
python3 99_compose_v8.py 2>&1 | grep "text issues;" | sed "s/; layout.*//"
