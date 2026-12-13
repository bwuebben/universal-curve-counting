"""Check numbered imports in the article against the companion's rebuilt aux."""
from pathlib import Path
from shutil import copyfile
from subprocess import run, PIPE, STDOUT
from tempfile import TemporaryDirectory
import re
import sys


def check():
    here = Path(__file__).resolve().parent
    companion = (Path(sys.argv[1]) if len(sys.argv) > 1
                 else here.parent/'paper_iii')
    refs = dict(row.split('\t') for row in
                (here/'checks/companion.tsv').read_text().splitlines())
    with TemporaryDirectory() as temp:
        tmp = Path(temp)
        for file in companion.glob('*.tex'):
            copyfile(file, tmp/file.name)
        result = run(['latexmk', '-pdf', '-halt-on-error', 'main.tex'],
                     cwd=tmp, stdout=PIPE, stderr=STDOUT)
        if result.returncode:
            raise SystemExit(result.stdout.decode(errors='replace')[-1000:])
        aux = (tmp/'main.aux').read_text()
        labels = dict(re.findall(r'\\newlabel\{([^}]+)\}\{\{([^}]+)\}', aux))
        for label, number in refs.items():
            if labels.get(label) != number:
                raise SystemExit(f'{label}: expected {number}, got {labels.get(label)}')
        title = re.search(r'pdftitle=\{([^}]+)\}', (tmp/'main.tex').read_text())[1]
        if title not in ' '.join((here/'references.tex').read_text().split()):
            raise SystemExit('Companion title mismatch')
    tex = '\n'.join(file.read_text() for file in here.glob('*.tex'))
    seen = set()
    for loc in re.findall(r'\\cite\[([^]]+)\]\{prim\}', tex):
        for typ, n in re.findall(
                r'(Theorem|Proposition|Lemma|Corollary)~(\d+\.\d+)', loc):
            prefix = {'Theorem': 'thm', 'Proposition': 'prop',
                      'Lemma': 'lem', 'Corollary': 'cor'}[typ]
            seen.add((prefix,n))
        for n in re.findall(r'\((\d+)\)', loc):
            seen.add(('eq',n))
        if loc.startswith(r'\S'):
            seen.update(('sec',n) for n in re.findall(r'\d+',loc))
    expected = {(key.split(':')[0],n) for key,n in refs.items()}
    if seen != expected:
        raise SystemExit(f'Unmatched locators {seen ^ expected}')
    print(f'Companion title and {len(refs)} locators agree.')


if __name__ == '__main__':
    check()
