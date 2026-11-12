import csv
import gzip
import os
import subprocess
import sys
import tempfile


def run_graph(executable, tech, output, threads, paths):
    proc = subprocess.Popen([executable, tech, output, threads], stdin=subprocess.PIPE)
    error = None
    try:
        for path in paths:
            opener = gzip.open if path.lower().endswith('.gz') else open
            with opener(path, 'rb') as stream:
                while True:
                    block = stream.read(1024 * 1024)
                    if not block:
                        break
                    proc.stdin.write(block)
    except BrokenPipeError:
        # A long-read run can stop early when its accepted-base limit is met.
        pass
    except BaseException as exc:
        error = exc
        proc.terminate()
    finally:
        try:
            proc.stdin.close()
        except BrokenPipeError:
            pass
        status = proc.wait()
    if error:
        raise error
    if status:
        raise subprocess.CalledProcessError(status, executable)


def main():
    if len(sys.argv) != 4:
        raise SystemExit('usage: run.sh manifest.tsv out.fa threads')
    manifest, output, threads = sys.argv[1:]
    if int(threads) < 1:
        raise SystemExit('threads must be positive')
    if int(threads) == 1 and hasattr(os, 'sched_getaffinity'):
        os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
    base = os.path.dirname(os.path.abspath(manifest))
    with open(manifest, newline='') as stream:
        rows = list(csv.DictReader(stream, delimiter='\t'))
    if not rows:
        raise SystemExit('empty manifest')
    tech = rows[0]['tech'].lower()
    if tech not in ('illumina', 'ont', 'hifi'):
        raise SystemExit('unsupported technology: ' + tech)
    if any(row['tech'].lower() != tech for row in rows):
        raise SystemExit('mixed technologies in one manifest are unsupported')
    paths = [os.path.join(base, x) for row in rows for x in row['files'].split(',') if x]
    if not paths:
        raise SystemExit('no read files in manifest')
    bindir = os.path.dirname(os.path.abspath(__file__))
    if tech != 'illumina':
        run_graph(os.path.join(bindir, 'assembler31'), tech, output, threads, paths)
        return
    with tempfile.TemporaryDirectory(prefix='.assemble-', dir=os.getcwd()) as tmp:
        graph51 = os.path.join(tmp, 'graph51.fa')
        graph31 = os.path.join(tmp, 'graph31.fa')
        run_graph(os.path.join(bindir, 'assembler51'), tech, graph51, threads, paths)
        run_graph(os.path.join(bindir, 'assembler31'), tech, graph31, threads, paths)
        subprocess.run([os.path.join(bindir, 'merge'), graph51, graph31, output], check=True)


if __name__ == '__main__':
    main()
