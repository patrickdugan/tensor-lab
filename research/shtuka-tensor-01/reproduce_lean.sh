#!/usr/bin/env bash
set -euo pipefail
if [[ $# != 2 ]]; then echo 'usage: reproduce_lean.sh release|date NEW_WORK_DIRECTORY' >&2; exit 2; fi
case "$1" in
  release) mathlib=fc4f59e577feb1a4956671bc04ac18aaaf8cd842; toolchain=leanprover/lean4:v4.36.0 ;;
  date) mathlib=52aa05ef6593d24ba15f7b297b0d20ca83bafcc4; toolchain=leanprover/lean4:v4.37.0-rc2 ;;
  *) echo 'unknown candidate' >&2; exit 2 ;;
esac
upstream=a553d7b2a2df63d07e7cf7203872f8a6d760c01f
for tool in git python3 elan lake; do command -v "$tool" >/dev/null || { echo "Missing $tool" >&2; exit 2; }; done
work="$2"; mkdir "$work"; cd "$work"
exec > >(tee audit.log) 2>&1
git clone --no-checkout https://github.com/wwwourstudio/Drinfeld-Shtuka.git source
cd source
git checkout --detach "$upstream"
test "$(git rev-parse HEAD)" = "$upstream"
python3 - "$mathlib" "$toolchain" <<'PY'
from pathlib import Path
import re, sys
one=Path('DrinfeldShtukaOneFile.lean').read_text()
names=['MatrixModel','Module','Scheme','P1Example','FrobeniusCategory','Affine']
starts=[m.start() for m in re.finditer(r'^/-! # Part (?:I|II|III|IV|V|VI)(?: -/|\.)',one,re.M)]
assert len(starts)==6, starts
norm=lambda s: '\n'.join(l for l in s.splitlines() if l.strip())
for i,name in enumerate(names):
    s=Path('DrinfeldShtuka',name+'.lean').read_text()
    assert norm(s[s.index('/-! # Part '):])==norm(one[starts[i]:starts[i+1] if i<5 else len(one)]), name
assert not re.search(r'\b(?:sorry|admit|axiom|unsafe)\b',one)
print('Static audit: all six bodies match; lexical scan passed; no kernel claim.')
p=Path('lakefile.toml'); s=p.read_text(); assert s.count('rev = "master"')==1
p.write_text(s.replace('rev = "master"',f'rev = "{sys.argv[1]}"'))
Path('lean-toolchain').write_text(sys.argv[2]+'\n')
PY
elan toolchain install "$toolchain"
lean --version
lake --version
lake update
test "$(git -C .lake/packages/mathlib rev-parse HEAD)" = "$mathlib"
test "$(cat .lake/packages/mathlib/lean-toolchain)" = "$toolchain"
python3 - "$mathlib" <<'PY'
import json, pathlib, subprocess, sys
root=pathlib.Path('.lake/packages')
lock=json.loads(pathlib.Path('lake-manifest.json').read_text())
ml=json.loads((root/'mathlib'/'lake-manifest.json').read_text())
by_name={p['name']:p for p in lock['packages']}
assert by_name['mathlib']['rev']==sys.argv[1]
for p in ml['packages']:
    assert by_name[p['name']]['rev']==p['rev'], ('lock mismatch',p['name'])
for name,p in by_name.items():
    if p['type']=='git':
        head=subprocess.check_output(['git','-C',str(root/name),'rev-parse','HEAD'],text=True).strip()
        assert head==p['rev'], (name,head,p['rev'])
        print(name,head)
PY
cp lake-manifest.json ../resolved-lake-manifest.json
lake exe cache get
lake build
lake env lean DrinfeldShtukaOneFile.lean | tee ../explicit-axioms.log
echo 'Build commands passed. Review warnings and complete axiom closure audit before qualification.'
