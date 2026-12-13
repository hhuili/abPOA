import re, sys, os
from libc.stdlib cimport malloc, free
from libc.stdint cimport uint8_t
from array import array
from collections import defaultdict as dd
cimport cython
from cabpoa cimport *
from libc.string cimport strcpy


cdef class msa_result:
    cdef int n_seq
    cdef int n_cons
    cdef clu_n_seq, clu_read_ids, cons_len, cons_seq, cons_cov, cons_qv  # _cons_len:[int], _cons_seq:['']
    cdef int msa_len
    cdef msa_seq  # _msa_seq:['']

    def __cinit__(self, n_seq, n_cons, clu_n_seq, clu_read_ids, cons_len, cons_seq, cons_cov, cons_qv, msa_len, msa_seq):
        self.n_seq = n_seq
        self.n_cons = n_cons
        self.clu_n_seq = clu_n_seq
        self.clu_read_ids = clu_read_ids
        self.cons_len = cons_len
        self.cons_seq = cons_seq
        self.cons_cov = cons_cov
        self.cons_qv = cons_qv
        self.msa_len = msa_len
        self.msa_seq = msa_seq

    @property
    def n_seq(self): return self.n_seq

    @property
    def n_cons(self): return self.n_cons

    @property
    def clu_n_seq(self): return self.clu_n_seq

    @property
    def clu_read_ids(self): return self.clu_read_ids

    @property
    def cons_len(self): return self.cons_len

    @property
    def cons_seq(self): return self.cons_seq

    @property
    def cons_cov(self): return self.cons_cov

    @property
    def cons_qv(self): return self.cons_qv

    @property
    def msa_len(self): return self.msa_len

    @property
    def msa_seq(self): return self.msa_seq

    def print_msa(self): 
        if not self.msa_seq: return
        for i, s in enumerate(self.msa_seq):
            if i < self.n_seq:
                print(f'>Seq_{i+1}')
            else:
                if self.n_cons > 1:
                    cons_id = f'_{i-self.n_seq+1} {",".join(list(map(str, self.clu_read_ids[i-self.n_seq])))}'
                else:
                    cons_id = ''
                print(f'>Consensus_sequence{cons_id}')
            print(s)
        return


# Upstream reserves m-1 for an unknown symbol / MF gap votes and m for MSA gaps.
# Leave that slot unused so all 128 ASCII codes score and vote normally.
cdef enum:
    ASCII_SIZE = 128
    ASCII_M = ASCII_SIZE + 1


def set_seq_int_dict(m):
    if m == ASCII_SIZE:
        encode = {chr(i): i for i in range(ASCII_SIZE)}
        decode = {i: chr(i) for i in range(ASCII_SIZE)}
        decode[ASCII_M] = '-'
        return encode, decode
    if m == 5:  # ACGTN ==> 01234, U ==> 4
        seqs = 'ACGUTN'
        ints = [0, 1, 2, 3, 3, 4]
    elif m == 27:  # ACGTN    ==> 01234, BDEFH... ==> 56789...
        seqs = 'ACGTNBDEFHIJKLMOPQRSUVWXYZ*'
        ints = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26]
    else:
        raise Exception(f'Unexpected m: {m}')

    seq2int_dict = dd(lambda: m-1)
    int2seq_dict = dd(lambda: '-')
    for s, i in zip(seqs, ints):
        seq2int_dict[s] = i
        seq2int_dict[s.lower()] = i
        int2seq_dict[i] = s
    return seq2int_dict, int2seq_dict


cdef class msa_aligner:
    cdef abpoa_t *ab
    cdef abpoa_para_t abpt
    cdef seq2int_dict, int2seq_dict
    cdef char* _score_mat_fn
    cdef bytes _score_mat_fn_b

    def __cinit__(self, aln_mode='g', is_aa=False, is_ascii=False,
                  match=2, mismatch=4, score_matrix=b'', gap_open1=4, gap_open2=24, gap_ext1=2, gap_ext2=1,
                  extra_b=10, extra_f=0.01,
                  cons_algrm='HB'):
        self.ab = abpoa_init()

        if aln_mode == 'g':
            self.abpt.align_mode = ABPOA_GLOBAL_MODE
        elif aln_mode == 'l':
            self.abpt.align_mode = ABPOA_LOCAL_MODE
        elif aln_mode == 'e':
            self.abpt.align_mode = ABPOA_EXTEND_MODE
        else:
            raise Exception(f'Unknown align mode: {aln_mode}')
        if not isinstance(is_ascii, bool):
            raise TypeError("is_ascii must be a boolean. Pass match and mismatch by keyword.")
        if is_ascii and is_aa:
            raise ValueError("is_ascii and is_aa cannot both be enabled")
        if is_ascii and score_matrix:
            raise ValueError("Use match and mismatch for ASCII tokens. score_matrix requires a biological alphabet.")
        self.abpt.m = ASCII_M if is_ascii else (27 if is_aa else 5)
        self.abpt.mat = <int*>malloc(self.abpt.m * self.abpt.m * cython.sizeof(int))
        if self.abpt.mat == NULL:
            raise MemoryError()
        self.abpt.match = match
        self.abpt.mismatch = mismatch

        if score_matrix:
            self.abpt.use_score_matrix = 1
            _score_mat_fn_b = score_matrix.encode('utf-8')
            _score_mat_fn = <char*> malloc(len(_score_mat_fn_b) + 1)
            strcpy(_score_mat_fn, _score_mat_fn_b)
            self.abpt.mat_fn = _score_mat_fn

        self.abpt.gap_open1 = gap_open1
        self.abpt.gap_open2 = gap_open2
        self.abpt.gap_ext1 = gap_ext1
        self.abpt.gap_ext2 = gap_ext2
        self.abpt.ret_cigar = 1

        self.abpt.wb = extra_b
        self.abpt.wf = extra_f 
        self.abpt.use_qv = 0
        self.abpt.end_bonus = -1 # disable end_bonus/zdrop
        self.abpt.zdrop = -1
        self.abpt.disable_seeding = 1
        self.abpt.progressive_poa = 0
        if cons_algrm.upper() == 'MF':
            self.abpt.cons_algrm = ABPOA_MF
        elif cons_algrm.upper() == 'HB':
            self.abpt.cons_algrm = ABPOA_HB
        else:
            raise Exception(f'Unknown conseneus calling mode: {cons_algrm}')

        self.seq2int_dict, self.int2seq_dict = set_seq_int_dict(ASCII_SIZE if is_ascii else self.abpt.m)

    cdef list _prepare_sequences(self, seqs):
        # Check the entire batch before changing the graph or its output settings.
        if isinstance(seqs, (str, bytes)):
            raise TypeError("Pass a collection of sequences, even for a single read")
        rows = list(seqs)
        for i, seq in enumerate(rows):
            if self.abpt.m == ASCII_M:
                if not isinstance(seq, str):
                    raise TypeError("ASCII mode requires str sequences")
                if not seq.isascii():
                    raise ValueError("ASCII mode accepts only characters 0 through 127")
            elif not isinstance(seq, str):
                # Keep supporting sequence objects that yield DNA or protein letters.
                rows[i] = ''.join(seq)
        return rows

    cdef void _reset_graph(self, int length):
        # A graph built without read IDs lacks the edge and rank buffers for MSA.
        cdef bint had_ids = self.abpt.use_read_ids
        self.abpt.use_read_ids = 0
        abpoa_post_set_para(&self.abpt)
        if self.abpt.use_read_ids != had_ids and self.ab[0].abs[0].n_seq:
            abpoa_free(self.ab)
            self.ab = abpoa_init()
        abpoa_reset(self.ab, &self.abpt, length)

    def __dealloc__(self):
        free(self.abpt.mat)
        if self.ab != NULL:
            abpoa_free(self.ab)

    def __bool__(self):
        return self.ab != NULL

    cdef object _prepare_weights(self, seqs, qscores):
        # A failed batch must not change the graph, even if only its last row is invalid.
        if qscores is None:
            return None
        if len(qscores) != len(seqs):
            raise ValueError('qscores must contain one entry per input sequence.')
        rows = []
        for seq, scores in zip(seqs, qscores):
            row = array('i', map(int, scores))
            if len(row) != len(seq):
                raise ValueError('Each qscore array must have the same length as its sequence.')
            if min(row, default=0) < 0:
                raise ValueError('Qscores must be non-negative integers.')
            rows.append(row)
        return rows

    cdef void _add_sequences(self, seqs, qscores, int exist_n, int tot_n):
        cdef uint8_t *bseq
        cdef int *weights = NULL
        cdef int seq_l
        cdef Py_ssize_t i
        cdef abpoa_res_t res

        cdef int[::1] row
        for read_i, seq in enumerate(seqs):
            seq_l = len(seq)
            bseq = <uint8_t*>malloc(seq_l * cython.sizeof(uint8_t))
            if bseq == NULL:
                raise MemoryError()
            weights = NULL
            res.n_cigar = 0
            res.graph_cigar = NULL
            try:
                for i in range(seq_l):
                    bseq[i] = self.seq2int_dict[seq[i]]
                if qscores is not None and seq_l:
                    row = qscores[read_i]
                    weights = &row[0]
                abpoa_align_sequence_to_graph(self.ab, &self.abpt, bseq, seq_l, &res)
                abpoa_add_graph_alignment(self.ab, &self.abpt, bseq, weights, seq_l, NULL, res, exist_n+read_i, tot_n, 1)
            finally:
                free(bseq)
                if res.n_cigar:
                    free(res.graph_cigar)

    def msa(self, seqs, out_cons, out_msa, max_n_cons=1, min_freq=0.25, out_pog=b'', incr_fn=b'', qscores=None):
        if out_pog:
            if self.abpt.m == ASCII_M:
                raise ValueError("out_pog uses a nucleotide palette and cannot render ASCII tokens")
            out_pog = os.fsencode(out_pog)

        self.msa_align(seqs, out_cons, out_msa, max_n_cons, min_freq, incr_fn, qscores)
        result = self.msa_output()
        if out_pog:
            self.abpt.out_pog = out_pog
            abpoa_dump_pog(self.ab, &self.abpt)
            self.abpt.out_pog = NULL
        return result

    def msa_align(self, seqs, out_cons, out_msa, max_n_cons=1, min_freq=0.25, incr_fn=b'', qscores=None):
        cdef int exist_n = 0
        cdef int seq_n, first_len
        cdef bint want_cons = bool(out_cons), want_msa = bool(out_msa)
        cdef double freq = min_freq

        seqs = self._prepare_sequences(seqs)
        seq_n = len(seqs)
        if not seq_n:
            raise ValueError("Expected at least one input sequence")
        first_len = len(seqs[0])
        qscores = self._prepare_weights(seqs, qscores)
        if max_n_cons not in (1, 2):
            raise ValueError("max_n_cons must be 1 or 2")
        if incr_fn:
            incr_fn = os.fsencode(incr_fn)

        self.abpt.out_cons = want_cons
        self.abpt.out_msa = want_msa
        self.abpt.max_n_cons = max_n_cons
        self.abpt.min_freq = freq
        self.abpt.use_qv = qscores is not None
        self._reset_graph(first_len)
        if incr_fn:
            self.abpt.incr_fn = incr_fn
            abpoa_restore_graph(self.ab, &self.abpt)
            self.abpt.incr_fn = NULL
            exist_n = self.ab[0].abs[0].n_seq

        self.ab[0].abs[0].n_seq = exist_n + seq_n
        self._add_sequences(seqs, qscores, exist_n, exist_n + seq_n)
        return self

    def msa_add(self, new_seqs, qscores=None):
        cdef int exist_n = self.ab[0].abs[0].n_seq
        cdef int tot_n
        if not exist_n:
            raise ValueError("Run msa() or msa_align() before adding sequences")
        new_seqs = self._prepare_sequences(new_seqs)
        qscores = self._prepare_weights(new_seqs, qscores)
        tot_n = exist_n + len(new_seqs)
        self.ab[0].abs[0].n_seq = tot_n
        if qscores is not None:
            self.abpt.use_qv = 1
        self._add_sequences(new_seqs, qscores, exist_n, tot_n)
        return self

    def msa_output(self):
        cdef abpoa_cons_t abc
        if self.abpt.out_msa:
            abpoa_generate_rc_msa(self.ab, &self.abpt)
        elif self.abpt.out_cons:
            abpoa_generate_consensus(self.ab, &self.abpt)
        seq_n = self.ab[0].abs[0].n_seq
        abc = self.ab[0].abc[0]

        n_cons, clu_n_seq, clu_read_ids, cons_len, cons_seq, cons_cov, cons_qv, msa_len, msa_seq = 0, [], [], [], [], [], [], 0, []
        n_cons = abc.n_cons
        for i in range(n_cons):
            clu_n_seq.append(abc.clu_n_seq[i])
            cons_len.append(abc.cons_len[i])
            clu_read_ids1, cons_seq1, cons_cov1, cons_qv1 = [], '', [], ''
            for j in range(abc.clu_n_seq[i]):
                clu_read_ids1.append(abc.clu_read_ids[i][j])
            clu_read_ids.append(clu_read_ids1)
            for j in range(abc.cons_len[i]):
                c = abc.cons_base[i][j]
                if isinstance(c, bytes): c = ord(c)
                cons_seq1 += self.int2seq_dict[c]
                cons_cov1.append(abc.cons_cov[i][j])
                if abc.cons_phred_score != NULL:
                    cons_qv1 += chr(abc.cons_phred_score[i][j])
            cons_seq.append(cons_seq1)
            cons_cov.append(cons_cov1)
            cons_qv.append(cons_qv1)

        msa_len = abc.msa_len
        if msa_len > 0:
            for i in range(abc.n_seq + n_cons):
                msa_seq1 = ''
                for c in abc.msa_base[i][:msa_len]:
                    if isinstance(c, bytes): c = ord(c)
                    msa_seq1 += self.int2seq_dict[c]
                msa_seq.append(msa_seq1)
        return msa_result(seq_n, n_cons, clu_n_seq, clu_read_ids, cons_len, cons_seq, cons_cov, cons_qv, msa_len, msa_seq)
