"""Check an isolated copy of the article against the supplied PDF and test log."""
import argparse
from pathlib import Path
import re
from shutil import copyfile
from subprocess import run, PIPE, STDOUT
import sys
from tempfile import TemporaryDirectory


def require(ok, description):
    if not ok:
        raise SystemExit(description)


def execute(args, cwd):
    job = run(args, cwd=cwd, stdout=PIPE, stderr=STDOUT)
    if job.returncode:
        raise SystemExit(job.stdout.decode(errors="replace")[-2400:])
    return job.stdout


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--render', action='store_true',
                        help='Compare every page rendered by pdftoppm at 120 dpi.')
    opts = parser.parse_args()
    src = Path(__file__).resolve().parent
    with TemporaryDirectory() as tmp:
        d = Path(tmp)
        for file in src.glob('*.tex'):
            copyfile(file, d/file.name)
        files = ['main'] + re.findall(r'\\input\{([^}]+)\}', (d/'main.tex').read_text())
        require(set(files) == {p.stem for p in d.glob('*.tex')}, 'Source list mismatch')
        tex = '\n'.join((d/(name+'.tex')).read_text() for name in files)
        checkdir = src/'checks'
        out = d/'checks'
        out.mkdir()
        scripts = sorted(checkdir.glob('check_*.py'))
        require(len(scripts) == 3, 'Missing tests')
        for script in scripts:
            copyfile(script, out/script.name)
        for script in scripts:
            cmd = (['sage', '-python'] if 'sage.all' in script.read_text() or 'from sympy' in script.read_text()
                   else [sys.executable, '-B'])
            baseline = checkdir/(script.stem[6:]+'_results.txt')
            require(execute(cmd+[script.name], out) == baseline.read_bytes(),
                    'Calculation mismatch in '+script.name)
            print(script.name, 'matched', flush=True)
        execute(['latexmk', '-pdf', '-halt-on-error', 'main.tex'], d)
        log = (d/'main.log').read_text()
        bad = [s for s in log.splitlines() if re.search(
            r'undefined|multiply defined|Warning:|Overfull', s, re.I)]
        require(not bad, bad)
        items = re.findall(r'\\bibitem(?:\[[^]]*\])?\{([^}]+)\}', tex)
        cited = {k for group in re.findall(r'\\cite(?:\[[^]]*\])?\{([^}]+)\}', tex)
                 for k in map(str.strip,group.split(','))}
        require(cited == set(items) and len(items) == len(cited), 'Bibliography mismatch')
        links = set(re.findall(r'\\href\{([^}]+)\}', tex))
        docs = (src/'main.pdf', d/'main.pdf')
        for f in docs:
            execute(['qpdf', '--check', str(f)], d)
            uris = execute(['pdfinfo', '-url', str(f)], d).decode()
            require(links == set(re.findall(r'https?://\S+', uris)), 'PDF URL mismatch')
        pages = [execute(['pdftotext', '-layout', str(f), '-'], d) for f in docs]
        require(pages[0] == pages[1], 'Extracted page text differs')
        print('Clean build, PDF structure, references and extracted text verified.')
        print(len(cited), 'bibliography entries,', len(links), 'distinct URLs.')
        if opts.render:
            for page in range(1, pages[0].count(b'\f')+1):
                images = [execute(['pdftoppm', '-r', '120', '-f', str(page),
                                   '-l', str(page), '-singlefile', str(f)], d)
                          for f in docs]
                require(images[0] and images[0] == images[1], f'Rendering differs at {page}')
            print('All rendered pages matched at 120 dpi.')


if __name__ == '__main__':
    main()
