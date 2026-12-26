#!/usr/bin/env python3
"""Drive the real Swing wizard with OS-level mouse and keyboard events on a private X display.

Needs the Xvfb server and the twm window manager (Debian/Ubuntu packages xvfb and twm);
--xvfb/--twm or DESEQ_XVFB/DESEQ_TWM point to other binaries. Every activation is a
java.awt.Robot event through the window system, including the native drag-and-drop that is
the only way to assign samples to groups. Afterwards every written file is audited against
the same-JAR original workflow evidence. This is not a human usability test.
"""
import argparse
import csv
import hashlib
import itertools
import json
import os
import shutil
import subprocess
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DEMO = ROOT/'demodata'
DRIVER = ROOT/'verify/oracle/GuiDesktopWizard.java'

# One entry per verified step of the driver, in this order; each must be contained in the
# printed step description. Keep in sync with GuiDesktopWizard.run().
STEPS = [
    'imported matrix through the file chooser: Loaded 31896 genes × 12 samples',
    'unassigned samples listed in matrix order: 12',
    'group J15 assembled by drag and drop: [J15J90_1, J15J90_2, J15J90_3]',
    'group J21 assembled by drag and drop: [J21J26_1, J21J26_2, J21J26_3]',
    'group T15 assembled by drag and drop: [T15J90_1, T15J90_2, T15J90_3]',
    'group T21 assembled by drag and drop: [T21J26_1, T21J26_2, T21J26_3]',
    "dialog 'Duplicate Name': group not created",
    'group removed with its button; samples are unassigned again: 3',
    'unassigned samples need confirmation before continuing',
    'group T21 re-created by drag and drop: [T21J26_1, T21J26_2, T21J26_3]',
    'comparison J15 vs J21 added: row 1',
    'comparison T15 vs T21 added: row 2',
    'comparison J15 vs T15 added: row 3',
    'comparison J21 vs T21 added: row 4',
    "dialog 'Invalid Selection': comparison of a group with itself refused",
    "dialog 'Duplicate': repeated comparison refused",
    'output directory chosen through the directory chooser',
    "dialog 'Error': invalid output directory refused",
    'analysis completed; results tab opened with 4 comparisons',
    'exported J21_vs_J15: full and significant tables',
    'exported T15_vs_J15: full and significant tables',
    'exported T21_vs_J21: full and significant tables',
    'exported T21_vs_T15: full and significant tables',
    'configuration saved through the File menu: wizard-config.json',
    'existing configuration kept when replacement is declined',
    "dialog 'Error': existing results are not overwritten",
    'cancelled analysis published nothing and left no staging folder',
    "dialog 'Error': invalid count matrix refused; loaded data kept",
    "dialog 'Error': inconsistent configuration refused",
    'configuration loaded into a fresh window: Loaded configuration: 31896 genes × 12 samples, '
    '4 sample groups, 4 comparisons',
    'analysis after loading the configuration completed: 12 files',
    'thresholds set through the spinners (padj 0.05, log2 fold change 0.5): 12 files',
]


def sha(path):
    if not path.is_file() or path.is_symlink():
        raise ValueError('Expected regular file: '+str(path))
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def verify_csv(original, exported, filtered):
    """The export must carry every original token of the R table, cell by cell."""
    count = up = down = 0
    with original.open(encoding='utf-8', newline='') as source, exported.open(encoding='utf-8', newline='') as dest:
        rows = csv.reader(source, delimiter='\t', quoting=csv.QUOTE_NONE, strict=True)
        actual = csv.reader(dest, strict=True)
        for index, (left, right) in enumerate(itertools.zip_longest(rows, actual)):
            require(left is not None and len(left) == 6 and left == right,
                    f'CSV cell or row count mismatch: {exported.name} row {index}')
            if index == 0:
                require(left == ['gene','baseMean','log2FoldChange','lfcSE','pvalue','padj'], 'Bad table schema')
            else:
                count += 1
                if filtered:
                    up += float(left[2]) > 0
                    down += float(left[2]) < 0
    require(count > 0, 'Unexpected empty demo export')
    return count, up, down


def table_rows(path):
    with path.open(encoding='utf-8', newline='') as source:
        rows = [line.split('\t') for line in source.read().split('\n')]
    require(rows[-1] == [''], 'Missing final newline: '+str(path))
    return rows[:-1]


def significant(row, max_padj, min_abs_lfc):
    # An NA adjusted p-value (independent filtering) or estimate never passes, as in DiffAnalysis.
    try:
        return float(row[5]) <= max_padj and abs(float(row[2])) >= min_abs_lfc
    except ValueError:
        return False


def audit(workflows, out, inputs):
    """Recompute every claim from the raw files the wizard wrote."""
    log = (out/'run.log').read_text(encoding='utf-8', errors='replace')
    lines = [line for line in log.splitlines() if line.startswith('DESKTOP')]
    require(lines and lines[-1] == 'DESKTOP_WIZARD_OK steps=%d' % len(STEPS),
            'Driver did not finish: '+str(lines[-1:] or log[-600:]))
    require(not any('retry' in line or 'debug' in line or 'FAILED' in line for line in lines),
            'Driver needed a retried click or reported a failure')
    steps = [line for line in lines if line.startswith('DESKTOP step=')]
    require(len(steps) == len(STEPS), 'Wrong step count %d' % len(steps))
    for number, (line, expected) in enumerate(zip(steps, STEPS), 1):
        require(line.startswith('DESKTOP step=%d ok ' % number) and expected in line,
                'Step %d differs: %s' % (number, line[:200]))

    report = json.loads((workflows/'original-true/workflow.json').read_bytes())
    require(report['passed'] and report['ref_at_first'] == 'true' and report['bits']['passed']
            and inputs['jar'] in report['inputs'].values() and len(report['files']) == 12,
            'Unbound R workflow evidence')
    reference = report['files']

    def run_files(folder):
        names = sorted(p.name for p in folder.iterdir())
        require(not any(name.startswith('.') for name in names), 'Staging leftover in '+folder.name)
        require(names == sorted(reference), 'Wrong file set in %s: %s' % (folder.name, names))
        hashes = {}
        for name in names:
            digest = sha(folder/name)
            require(digest == reference[name]['reference_sha256'] == sha(workflows/'original-true/R'/name),
                    'Bytes differ from R: %s/%s' % (folder.name, name))
            hashes[name] = digest
        return hashes

    run1 = run_files(out/'run-1')
    run2 = run_files(out/'run-2')          # same configuration reloaded from the saved file
    require(run1 == run2, 'Reloaded configuration produced different files')

    pairs = [line.split('\t') for line in (DEMO/'comp.info').read_text(encoding='utf-8').splitlines()
             if line.strip()]
    # run-3: thresholds typed into the spinners. Full tables and plots must stay identical;
    # the filtered table must be exactly the rows satisfying the new thresholds, in order.
    run3 = sorted(p.name for p in (out/'run-3').iterdir())
    expected3 = sorted(a+'_vs_'+b+suffix for a, b in pairs
                       for suffix in ('_results.all.xls', '_results.filtered.xls', '_MAplot.pdf'))
    require(run3 == expected3, 'Wrong file set in run-3: %s' % run3)
    filtered_rows = 0
    for a, b in pairs:
        prefix = a+'_vs_'+b
        require(sha(out/'run-3'/(prefix+'_results.all.xls')) == run1[prefix+'_results.all.xls']
                and sha(out/'run-3'/(prefix+'_MAplot.pdf')) == run1[prefix+'_MAplot.pdf'],
                'Thresholds changed the full table or plot of '+prefix)
        full = table_rows(out/'run-3'/(prefix+'_results.all.xls'))
        rows = [row for row in full[1:] if significant(row, 0.05, 0.5)]
        require(table_rows(out/'run-3'/(prefix+'_results.filtered.xls')) == [full[0]]+rows,
                'Filtered table does not follow padj <= 0.05 and |log2FC| >= 0.5: '+prefix)
        filtered_rows += len(rows)

    exports = out/'exports'
    total = up = down = 0
    export_hashes = {}
    for a, b in pairs:
        for kind, filtered in (('all', False), ('significant', True)):
            table = a+'_vs_'+b+('_results.padj01.logFC2.xls' if filtered else '_results.all.xls')
            export = exports/(b+'_vs_'+a+'.'+kind+'.csv')
            require(export.is_file(), 'Missing export: '+export.name)
            count, u, d = verify_csv(workflows/'original-true/R'/table, export, filtered)
            total += count
            up += u
            down += d
            export_hashes[export.name] = sha(export)
    require(sorted(export_hashes) == sorted(p.name for p in exports.iterdir()), 'Unexpected export inventory')

    info = [line.split('\t') for line in (DEMO/'sample.info').read_text(encoding='utf-8').splitlines()
            if line.strip()]
    groups = {}
    for sample, _, group in info:
        groups.setdefault(group, []).append(sample)
    config = json.loads((out/'wizard-config.json').read_bytes())
    # The wizard stores the absolute path it was given; the collector re-audits on another OS.
    matrix_path = inputs['demo'] + '/gene_count_matrix.csv'
    require(config == {'version': '1.0', 'countMatrixPath': matrix_path,
                       'groups': [{'name': name, 'samples': samples} for name, samples in groups.items()],
                       'comparisons': [{'control': a, 'treatment': b} for a, b in pairs]},
            'Saved configuration differs from what the wizard was driven with')
    require(not any((out/'cancelled').iterdir()), 'Cancelled analysis left files behind')
    require(not (out/'missing-directory').exists(), 'Invalid output directory was created')
    return {'passed': True, 'jar_sha256': inputs['jar'], 'driver_sha256': inputs['driver'],
            'checker_sha256': sha(Path(__file__)), 'xvfb_sha256': inputs['xvfb'], 'twm_sha256': inputs['twm'],
            'scope': 'real Swing wizard on a private X display driven by OS-level input (java.awt.Robot): '
                     'file choosers, native drag-and-drop, combo popups, spinners, menus, dialogs and cancellation; '
                     'not a human usability test',
            'demo_dir': inputs['demo'], 'steps': len(STEPS), 'step_log': steps,
            'identical_run_files': sorted(run1),
            'filtered_rows_at_padj005_lfc05': filtered_rows, 'exported_rows': total,
            'exported_up_down': [up, down], 'export_hashes': export_hashes}


def free_display():
    for number in range(90, 200):
        if not Path('/tmp/.X11-unix/X%d' % number).exists():
            return number
    raise ValueError('No free X display number')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jar', type=Path, required=True)
    parser.add_argument('--workflows', type=Path, required=True, help='parent of original-true')
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--xvfb', type=Path, help='default: DESEQ_XVFB or Xvfb on PATH')
    parser.add_argument('--twm', type=Path, help='default: DESEQ_TWM or twm on PATH')
    args = parser.parse_args()
    jar, base, out = args.jar.resolve(strict=True), args.workflows.resolve(strict=True), args.out.absolute()
    xvfb = args.xvfb or (Path(os.environ['DESEQ_XVFB']) if os.environ.get('DESEQ_XVFB') else None) \
        or (Path(shutil.which('Xvfb')) if shutil.which('Xvfb') else None)
    twm = args.twm or (Path(os.environ['DESEQ_TWM']) if os.environ.get('DESEQ_TWM') else None) \
        or (Path(shutil.which('twm')) if shutil.which('twm') else None)
    require(xvfb is not None and twm is not None, 'Xvfb and twm are required; install the xvfb and twm packages')
    xvfb, twm = Path(xvfb).resolve(strict=True), Path(twm).resolve(strict=True)
    require(os.pathsep not in str(jar) and os.pathsep not in str(out), 'Ambiguous classpath')
    out.mkdir()
    classes = out/'classes'
    classes.mkdir()
    inputs = {'jar': sha(jar), 'driver': sha(DRIVER), 'xvfb': sha(xvfb), 'twm': sha(twm)}
    inputs['demo'] = str(DEMO)
    for name in ('gene_count_matrix.csv', 'sample.info', 'comp.info'):
        inputs[name] = sha(DEMO/name)
    env = dict(os.environ, LC_ALL='C.UTF-8', TZ='UTC')
    for key in ('CLASSPATH', 'JAVA_TOOL_OPTIONS', 'JDK_JAVA_OPTIONS', 'JDK_JAVAC_OPTIONS', '_JAVA_OPTIONS'):
        env.pop(key, None)
    subprocess.run(['javac', '--release', '11', '-encoding', 'UTF-8', '-proc:none', '-cp', str(jar),
                    '-d', str(classes), str(DRIVER)], check=True, cwd=out, env=env, timeout=180)
    number = free_display()
    display = ':%d' % number
    rc = out/'twm.rc'
    rc.write_text('DecorateTransients\nNoTitleFocus\n', encoding='utf-8', newline='\n')
    display_env = dict(env, DISPLAY=display)
    with (out/'display.log').open('xb') as display_log:
        server = subprocess.Popen([str(xvfb), display, '-screen', '0', '1600x1000x24', '-nolisten', 'tcp',
                                   '-noreset', '-ac', '-fp', 'built-ins'], stdout=display_log,
                                  stderr=subprocess.STDOUT, env=env)
        manager = None
        try:
            for _ in range(150):
                if Path('/tmp/.X11-unix/X%d' % number).exists():
                    break
                require(server.poll() is None, 'Xvfb exited early')
                time.sleep(0.1)
            require(Path('/tmp/.X11-unix/X%d' % number).exists(), 'Xvfb did not open the display')
            # twm only opens its default fontset in the C locale.
            manager = subprocess.Popen([str(twm), '-display', display, '-f', str(rc)], stdout=display_log,
                                       stderr=subprocess.STDOUT, env=dict(display_env, LC_ALL='C', LANG='C'))
            time.sleep(1.0)
            require(manager.poll() is None, 'twm exited early')
            command = ['java', '-Xmx4g', '-Djava.awt.headless=false', '-Ddeseq2.pdf.epoch=946684800',
                       '-Duser.language=en', '-Duser.country=US', '-Dfile.encoding=UTF-8',
                       '-cp', str(jar)+os.pathsep+str(classes), 'org.deseq2.gui.panels.GuiDesktopWizard',
                       str(DEMO), str(out)]
            with (out/'run.log').open('xb') as log:
                subprocess.run(command, env=display_env, cwd=out, stdout=log, stderr=subprocess.STDOUT,
                               timeout=45*60)
        finally:
            for process in (manager, server):
                if process is not None and process.poll() is None:
                    process.terminate()
            for process in (manager, server):
                if process is not None:
                    try:
                        process.wait(timeout=15)
                    except subprocess.TimeoutExpired:
                        process.kill()
    require(all(sha(p) == h for p, h in ((jar, inputs['jar']), (DRIVER, inputs['driver']))), 'Inputs changed')
    result = audit(base, out, inputs)
    require(all(sha(DEMO/name) == inputs[name] for name in ('gene_count_matrix.csv', 'sample.info', 'comp.info')),
            'Demo inputs changed during the run')
    result['command'] = command
    result['xvfb'] = str(xvfb)
    result['twm'] = str(twm)
    (out/'gui-desktop.json').write_text(json.dumps(result, indent=2)+'\n', encoding='utf-8')
    print('GUI DESKTOP PASS steps=%d exports=%d rows=%d' % (len(STEPS), len(result['export_hashes']),
                                                             result['exported_rows']), inputs['jar'])


if __name__ == '__main__':
    main()
