#!/usr/bin/env python3
"""Exercise the inventory gate against disposable copies of a real release candidate."""
import contextlib
import importlib.util
import io
import json
import os
from pathlib import Path
import tempfile
import unittest
import zipfile

ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location('check_package_pure', ROOT/'verify/check_package_pure.py')
package = importlib.util.module_from_spec(spec)
spec.loader.exec_module(package)


@unittest.skipUnless(os.environ.get('ACCEPTANCE_ARTIFACT_DIR'), 'supply a freshly built pure artifact and classes')
class InventoryTests(unittest.TestCase):
    def setUp(self):
        build = Path(os.environ['ACCEPTANCE_ARTIFACT_DIR']).resolve(strict=True)
        self.jar = build/'deseq2-pure-java.jar'
        self.classes = build/'classes'

    def test_rejects_non_java11_class_and_modified_resource_or_dependency(self):
        with contextlib.redirect_stdout(io.StringIO()):
            receipt, bom = package.inventory(self.jar, self.classes)
        self.assertTrue(receipt['class_inventory_passed'])
        self.assertEqual(6, len(bom['components']))
        self.assertEqual(55, max(receipt['class_majors']))
        self.assertTrue(receipt['license_signoff'], receipt['license_problems'])
        self.assertEqual(receipt['license_decision']['notice_sha256'],
                         package.sha((ROOT/'NOTICE').read_bytes()))
        for name, why in [('org/deseq2/DiffAnalysis.class', 'Unsupported class major'),
                          ('org/deseq2/analysis/pdf/Helvetica.afm', 'Changed numeric/graphics resource'),
                          ('licenses/ludovic-netlib-MIT.txt', 'Changed third-party license'),
                          ('NOTICE', 'Changed NOTICE'),
                          ('META-INF/MANIFEST.MF', 'manifest attribute'),
                          ('org/netlib/lapack/Dgetrf.class', 'Unexpected class bytes')]:
            with self.subTest(member=name), tempfile.TemporaryDirectory() as work:
                mutated = Path(work)/'candidate.jar'
                with zipfile.ZipFile(self.jar) as source, zipfile.ZipFile(mutated, 'x') as dest:
                    self.assertIn(name, source.namelist())
                    for member in source.infolist():
                        raw = source.read(member)
                        if member.filename == name:
                            if name == 'org/deseq2/DiffAnalysis.class':
                                raw = raw[:6] + bytes([0, 65]) + raw[8:]
                            elif name == 'META-INF/MANIFEST.MF':
                                raw = raw.replace(b'org.deseq2.DiffAnalysis', b'org.deseq2.WrongMain')
                            else:
                                raw = raw[:-1] + bytes([raw[-1] ^ 1])
                        dest.writestr(member, raw)
                with contextlib.redirect_stdout(io.StringIO()), self.assertRaisesRegex(ValueError, why):
                    package.inventory(mutated, self.classes)


class LicenseDecisionTests(unittest.TestCase):
    """The sign-off exists only for the NOTICE text the decision names, with every question closed."""

    def setUp(self):
        self.record = json.loads((ROOT/'verify/config/license-decision.json').read_bytes())
        self.provenance = json.loads((ROOT/'verify/config/java-upstreams.json').read_bytes())

    def decide(self, record=None, notice=None):
        return package.license_decision(self.record['notice_sha256'] if notice is None else notice,
                                        self.record if record is None else record, self.provenance)

    def test_the_recorded_decision_signs_off_the_repository_notice(self):
        self.assertEqual(self.record['notice_sha256'], package.sha((ROOT/'NOTICE').read_bytes()))
        self.assertEqual(self.decide(), (True, []))

    def test_another_notice_text_an_open_question_or_a_disagreeing_provenance_cannot_sign(self):
        self.assertEqual(self.decide(notice='0' * 64), (False, ['the decision does not name the NOTICE inside the artifact']))
        open_question = {**self.record, 'decisions': {k: v for k, v in self.record['decisions'].items() if k != 'apeglm'}}
        signed, problems = self.decide(record=open_question)
        self.assertFalse(signed)
        self.assertIn('the decision leaves a question open', problems)
        unsigned = {**self.record, 'signoff': False}
        self.assertFalse(self.decide(record=unsigned)[0])
        old_provenance = {**self.provenance, 'license_signoff': False}
        signed, problems = package.license_decision(self.record['notice_sha256'], self.record, old_provenance)
        self.assertFalse(signed)
        self.assertIn('dependency provenance disagrees with the decision', problems)


if __name__ == '__main__':
    unittest.main()
