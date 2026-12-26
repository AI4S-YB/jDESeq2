#!/usr/bin/env python3
"""Create a reproducible build/test source snapshot without copying any local corpus or native library.

Run Ant with -Dlib.dir=/absolute/path/to/locked/lib after extraction. The original
Java dependencies are kept separate from this source archive and are not replaced
by their stripped, merged variants from the runnable JAR. This is a build input
snapshot, not a claim of complete distribution-license compliance.
"""
import argparse
import hashlib
import json
from pathlib import Path
import stat
import zipfile

ROOT = Path(__file__).resolve().parents[1]
LOCK = ROOT / 'verify/config/pure-java-lock.json'
TEST_JARS = {
    'junit-4.13.2.jar': '8e495b634469d64fb8acfa3495a065cbacc8a0fff55ce1e31007be4c16dc57d3',
    'hamcrest-core-1.3.jar': '66fdef91e9739348df7a096aa384a5685f4e875584cce89386a7a47251c4d8e9',
}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def sources():
    names = set()
    for name in ('src/main/java', 'src/test/java'):
        names.update(p.relative_to(ROOT).as_posix() for p in (ROOT/name).rglob('*.java'))
    names.update(('build.xml', 'build-pure-java.xml', 'README.md', 'QUICK_START.md', 'LICENSE', 'NOTICE',
                  'run_analysis_jar.sh', 'run_gui_jar.sh', 'run_gui_jar.bat', '.gitattributes',
                  'verify/check_package_pure.py', 'verify/tests/check_artifact.py',
                  'verify/tests/GlibcLogResourceProbe.java', 'verify/tests/PureJavaBackendProbe.java',
                  'verify/tests/test_pure_java_backend.py', 'verify/check_offline_workflow.py',
                  'verify/oracle/OriginalWorkflowBits.java', 'verify/make_source_bundle.py',
                  'verify/config/pure-java-lock.json', 'verify/config/strict-corpus-lock.json',
                  'verify/check_extended_features.py', 'verify/tests/test_extended_features.py',
                  'verify/oracle/ExtendedShrinkBits.java', 'verify/oracle/extended_features.R',
                  'verify/oracle/gen_glibc_log2.py', 'verify/oracle/TransformMathCheck.java',
                  'verify/oracle/transform_math_oracle.R', 'verify/oracle/run_transform_math_check.sh',
                  'verify/oracle/AshrBitsCheck.java', 'verify/oracle/ashr_bits_oracle.R',
                  'verify/oracle/run_ashr_check.sh', 'verify/check_apple_features.py',
                  'verify/tests/test_apple_features.py', 'verify/oracle/apple_features.R',
                  'verify/oracle/AppleShrinkBits.java', 'verify/oracle/gen_psi_coefficients.py',
                  'verify/oracle/r_dist_bits_oracle.R', 'verify/oracle/RDistBitsCheck.java',
                  'verify/oracle/run_r_dist_check.sh', 'verify/oracle/qf_bits_oracle.R',
                  'verify/oracle/QuantileBitsCheck.java', 'verify/oracle/run_quantile_check.sh',
                  'verify/oracle/wald_hypotheses.R', 'verify/oracle/WaldHypothesesCheck.java',
                  'verify/oracle/run_wald_check.sh', 'verify/oracle/student_t_oracle.R',
                  'verify/oracle/StudentTBitsCheck.java', 'verify/oracle/NormalizationBitsCheck.java',
                  'verify/oracle/normalization_oracle.R', 'verify/oracle/run_normalization_check.sh',
                  'verify/oracle/ParallelAnalysisCheck.java', 'verify/check_parallel_workflow.py',
                  'verify/oracle/weights_core_oracle.R', 'verify/oracle/WeightsCoreBitsCheck.java',
                  'verify/oracle/run_weights_check.sh', 'verify/oracle/sizefactors_oracle.R',
                  'verify/oracle/SizeFactorsBitsCheck.java', 'verify/oracle/run_sizefactors_check.sh',
                  'verify/golden/size_factors/sf_oracle.bin', 'verify/oracle/vst_rlog_oracle.R',
                  'verify/oracle/run_vst_rlog_check.sh', 'verify/oracle/vst_rlog_golden.sha256'))
    names.update('verify/golden/transforms/' + name for name in (
        'inputs.bin', 'rlog_blind_default.bin', 'rlog_default_pv025.bin', 'rlog_err_length.bin',
        'rlog_frozen_icpt.bin', 'rlog_frozen_icpt_pv.bin', 'rlog_reuse_default.bin', 'vst_b0_p_n1000.bin',
        'vst_b1_l_n1000.bin', 'vst_b1_m_n1000.bin', 'vst_b1_p_n100.bin', 'vst_b1_p_n1000.bin',
        'vst_b1_p_n1234.bin', 'vst_b1_p_n333.bin', 'vst_err_eligible.bin', 'vst_err_rows.bin'))
    names.update('verify/golden/general_design/' + case + suffix for case in (
        'a_batch', 'a_twogroup', 'b_nf', 'c_weights', 'd_batch_nf_weights', 'd_nf_weights', 'e_continuous_w',
        'f_interaction', 'g_intercept', 'h_useT_weights', 'i_refit', 'j_lrt', 'k_lrt_weights', 'l_poscounts')
        for suffix in ('.in.bin', '.out.bin'))
    names.update(('verify/oracle/general_design_oracle.R', 'verify/oracle/GeneralDesignBitsCheck.java',
                  'verify/oracle/run_general_design_check.sh', 'verify/oracle/general_design_golden.sha256',
                  'verify/oracle/pipeline_options.R', 'verify/check_pipeline_options.py',
                  'verify/oracle/general_cli.R', 'verify/check_general_cli.py',
                  'verify/oracle/model_matrix_oracle.R', 'verify/oracle/gen_model_formula_golden.py',
                  'verify/fixtures/model-matrix/sample_info.csv',
                  'verify/oracle/dgelsd_direction_oracle.cpp', 'verify/oracle/gen_dgelsd_oracle.R',
                  'verify/oracle/gen_dgelsd_oracle_ext.R', 'verify/oracle/dgelsd_direction_standalone.cpp',
                  'verify/oracle/DgelsdDirectionCheck.java', 'verify/oracle/dgelsd_corpus.py',
                  'verify/oracle/run_dgelsd_check.sh'))
    names.update('verify/fixtures/three-file/' + name for name in ('comp.info', 'sample.info', 'counts.tsv', 'reference.json'))
    names.update('test_data/' + name for name in ('counts_realistic.csv', 'coldata_realistic.csv',
                 'r_size_factors_realistic.csv', 'r_coefficients_realistic.csv', 'r_dispersions_realistic.csv'))
    lock = json.loads(LOCK.read_bytes())
    names.update(lock['license_texts'])
    names.update(('docs/LICENSE_REVIEW.md', 'verify/config/license-decision.json'))
    names.update(('verify/config/java-upstreams.json', 'verify/config/core-reference-profile.json',
                  'verify/check_vm_replay.py', 'verify/check_apple_periods.py', 'verify/compare_strict.py',
                  'verify/capture_core_reference.R', 'verify/replay_core_reference.py',
                  'verify/oracle/gen_polygamma_trig.py', 'verify/oracle/GlibcPsiTrig.java.in',
                  'verify/oracle/polygamma_inputs.py', 'verify/oracle/polygamma_reference.R',
                  'verify/oracle/PolygammaProbe.java', 'verify/oracle/polygamma_compare.py',
                  'verify/oracle/run_polygamma_check.sh', 'bench/test_warm_core.py', 'bench/summarize_jfr.py', 'bench/evaluate_performance.py',
                  'bench/test_evaluate_performance.py', 'verify/config/performance-thresholds.json',
                  'verify/check_cli_options.py', 'verify/fetch_dependencies.py', 'verify/tests/test_dependencies.py'))
    names.update('verify/stages/' + name for name in ('capture.R','optim.R','synthetic.R','StageBits.java',
                                                      'OptimBits.java','run_stages.py'))
    names.update(('verify/check_gui_workflow.py', 'verify/oracle/GuiWorkflowCheck.java',
                  'verify/check_gui_desktop.py', 'verify/oracle/GuiDesktopWizard.java',
                  'verify/desktop_xvfb_namespace.sh', 'verify/fetch_private_xvfb.sh',
                  'verify/oracle/ParallelLibmCheck.java', 'verify/oracle/WriteTableBitsCheck.java',
                  'verify/README.md', 'bench/run_warm_core.py', 'bench/WarmCoreWorker.java',
                  'bench/warm_core_worker.R', 'bench/run_fair_benchmark.py', 'bench/run_fair_reference.R',
                  'bench/run_original_benchmark.py', 'verify/check_original_workflow.py',
                  'verify/oracle/freeze_r_pdf_clock.c', 'verify/oracle/original_workflow_bits.R'))
    for resource in lock['resources']:
        name = ('src/main/java/' if resource.endswith('.bin') else 'src/main/resources/') + resource
        names.add(name)
    return sorted(names)


def put(z, name, data):
    info = zipfile.ZipInfo(name, (2000, 1, 1, 0, 0, 0))
    info.create_system = 3
    info.external_attr = (stat.S_IFREG | (0o755 if name.endswith('.sh') else 0o644)) << 16
    z.writestr(info, data, compress_type=zipfile.ZIP_DEFLATED, compresslevel=9)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out', required=True, type=Path, help='new source zip')
    ap.add_argument('--lib-dir', type=Path, default=ROOT/'lib')
    args = ap.parse_args()
    lock = json.loads(LOCK.read_bytes())
    libraries = {name: entry['sha256'] for name, entry in lock['runtime'].items()}
    libraries.update(TEST_JARS)
    for name, digest in libraries.items():
        if sha((args.lib_dir/name).read_bytes()) != digest:
            raise ValueError('Dependency not locked: ' + name)
    payload = {}
    for name in sources():
        path = ROOT / name
        if not path.is_file() or path.is_symlink() or not path.resolve().is_relative_to(ROOT):
            raise ValueError('Invalid source: ' + name)
        payload[name] = path.read_bytes()
    receipt = {'schema': 1, 'scope': 'production, license texts, JUnit and selected checks; dependencies and full corpus external',
               'input_sha256': {k: sha(v) for k, v in payload.items()}, 'library_sha256': libraries}
    with zipfile.ZipFile(args.out, 'x') as archive:
        for name, data in payload.items():
            put(archive, name, data)
        put(archive, 'source-manifest.json', (json.dumps(receipt, sort_keys=True, indent=2) + '\n').encode())
    print('SOURCE SNAPSHOT', len(payload), 'files,', len(libraries), 'external dependencies;', sha(args.out.read_bytes()))


if __name__ == '__main__':
    main()
