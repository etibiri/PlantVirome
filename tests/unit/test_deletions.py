from plantvirome.steps.deletions import find_junctions

L = {"g": 1000}


def rec(read, flag, pos, cigar):
    return f"{read}\t{flag}\tg\t{pos}\t60\t{cigar}\t*\t0\t0\t*\t*"


def test_split_cigar_and_wrap():
    sam = []
    for i in range(3):   # deletion 100 -> 600 as two pieces, forward and reverse reads
        sam += [rec(f"s{i}", 16 * (i % 2), 1, "100M400S"), rec(f"s{i}", 2048 + 16 * (i % 2), 601, "100S400M")]
    sam += [rec("d", 0, 1, "100M500D400M")]                            # same variant, one CIGAR D
    sam += [rec("w", 0, 601, "400M100S"), rec("w", 2048, 1, "400S100M")]   # plain wrap 1000 -> 0: no deletion
    (v,) = find_junctions(sam, L, min_reads=1)
    assert (v["end"], v["start"], v["deleted_bp"], v["reads"]) == (100, 600, 500, 4)
    assert "kept_bp" not in v
    assert find_junctions(sam, L, min_reads=5) == []
