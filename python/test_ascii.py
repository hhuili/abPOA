import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from telox_pyabpoa import msa_aligner


class TestASCII(unittest.TestCase):
    def test_all_codes_including_nul_and_del(self):
        tokens = "".join(map(chr, range(128)))
        for mode in ("HB", "MF"):
            with self.subTest(mode=mode):
                aligner = msa_aligner(is_ascii=True, cons_algrm=mode)
                result = aligner.msa([tokens] * 2, out_cons=True, out_msa=True)
                self.assertEqual(result.cons_seq, [tokens])
                self.assertEqual(result.msa_seq, [tokens] * 3)

    def test_del_and_gap_are_distinct(self):
        for mode in ("HB", "MF"):
            aligner = msa_aligner(is_ascii=True, cons_algrm=mode)
            rows = ["x\x7fy"] * 3 + ["xy"] * 3
            result = aligner.msa(rows, out_cons=True, out_msa=True, max_n_cons=2)
            self.assertCountEqual(result.cons_seq, ["x\x7fy", "xy"])
            self.assertEqual(result.msa_seq[:6], ["x\x7fy"] * 3 + ["x-y"] * 3)

    def test_telox_tokens(self):
        tokens = "".join(chr(i) for i in range(33, 127) if i != 45)
        aligner = msa_aligner(aln_mode="e", is_ascii=True, extra_b=-1,
                              match=2, mismatch=3, gap_open1=4, gap_ext1=2,
                              gap_open2=20, gap_ext2=1)
        result = aligner.msa([tokens] * 3, out_cons=True, out_msa=False)
        self.assertEqual(result.cons_seq, [tokens])
        self.assertEqual(result.msa_seq, [])

    def test_quality_and_incremental_alignment(self):
        rows = ["#aZ", "#aZ", "#AZ"]
        qscores = [[1] * 3, [1] * 3, [50] * 3]
        direct = msa_aligner(is_ascii=True).msa(rows, True, True, qscores=qscores)
        self.assertEqual(direct.cons_seq, ["#AZ"])
        self.assertEqual(len(direct.cons_qv[0]), 3)
        aligner = msa_aligner(is_ascii=True)
        aligner.msa_align(rows[:2], True, True, qscores=qscores[:2])
        aligner.msa_add(rows[2:], qscores=qscores[2:])
        added = aligner.msa_output()
        self.assertEqual(added.cons_seq, direct.cons_seq)
        self.assertEqual(added.cons_qv, direct.cons_qv)
        self.assertEqual(added.msa_seq, direct.msa_seq)

    def test_restore_preserves_symbols(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "tokens.fa"
            path.write_text(">one\na!@Z\n>two\na!@Z\n", encoding="ascii")
            result = msa_aligner(is_ascii=True).msa(["a!@Z"], True, True, incr_fn=str(path))
            self.assertEqual(result.msa_seq, ["a!@Z"] * 4)

    def test_invalid_input_keeps_graph(self):
        aligner = msa_aligner(is_ascii=True)
        aligner.msa_align(["A@#Z"] * 2, True, False)
        with self.assertRaises(ValueError):
            aligner.msa_add(["A@#Z", "é"])
        with self.assertRaises(TypeError):
            aligner.msa([b"A@#Z"], True, False)
        with self.assertRaises(ValueError):
            aligner.msa_align(["雪"], True, False)
        result = aligner.msa_output()
        self.assertEqual(result.n_seq, 2)
        self.assertEqual(result.cons_seq, ["A@#Z"])

    def test_failed_quality_batch_keeps_existing_alignment(self):
        for ascii_mode, token in [(False, "ACC"), (True, "aQ!")]:
            aligner = msa_aligner(is_ascii=ascii_mode)
            aligner.msa_align([token] * 2, True, True)
            with self.assertRaises(ValueError):
                aligner.msa_add([token], qscores=[[3, 2]])
            with self.assertRaises(ValueError):
                aligner.msa_add([token] * 2, qscores=[[3] * 3, [3, -1, 3]])
            with self.assertRaises(ValueError):
                aligner.msa([token], True, True, qscores=[])
            result = aligner.msa_output()
            self.assertEqual(result.n_seq, 2)
            self.assertEqual(result.msa_seq, [token] * 3)
            self.assertEqual(result.cons_cov, [[2] * 3])

    def test_rejected_batch_preserves_output_mode(self):
        for options in ({}, {"is_aa": True}, {"is_ascii": True}):
            for out_msa in (False, True):
                aligner = msa_aligner(**options)
                aligner.msa_align(["ACGT"] * 2, True, out_msa)
                with self.assertRaises(TypeError):
                    aligner.msa_add(["AAAT", None])
                with self.assertRaises(ValueError):
                    aligner.msa_align(["AAAT"], True, not out_msa, max_n_cons=3)
                with self.assertRaises(ValueError):
                    aligner.msa([], True, not out_msa)
                if options.get("is_ascii"):
                    with self.assertRaises(ValueError):
                        aligner.msa(["AAAT"], True, not out_msa, out_pog="bad.png")
                result = aligner.msa_output()
                self.assertEqual(result.n_seq, 2)
                self.assertEqual(result.cons_seq, ["ACGT"])
                self.assertEqual(result.msa_seq, ["ACGT"] * 3 if out_msa else [])

    def test_incompatible_options(self):
        with self.assertRaises(TypeError):
            msa_aligner(unknown_option=True)
        with self.assertRaises(ValueError):
            msa_aligner(is_aa=True, is_ascii=True)
        with self.assertRaises(ValueError):
            msa_aligner(is_ascii=True, score_matrix="BLOSUM62.mtx")
        with self.assertRaises(ValueError):
            msa_aligner(is_ascii=True).msa(["!"], True, True, out_pog="plot.png")

    def test_reuse_and_default_alphabets(self):
        for options, text, expected in [
            ({}, "acgu", "ACGT"),
            ({"is_aa": True}, "mklv", "MKLV"),
            ({"is_ascii": True}, "a@#Z", "a@#Z"),
        ]:
            aligner = msa_aligner(**options)
            for out_msa in (False, True, False, True):
                result = aligner.msa([text] * 2, True, out_msa)
                self.assertEqual(result.cons_seq, [expected])
                self.assertEqual(result.msa_seq, [expected] * 3 if out_msa else [])


if __name__ == "__main__":
    unittest.main()
