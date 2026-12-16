"""Transactional scientific integrity tests for Classify."""

import csv
import json
import shutil

from pathlib import Path

import pytest

from plantvirome.config import Config
from plantvirome.steps import classify


ToolError = classify.ToolError

pytestmark = pytest.mark.skipif(
    not shutil.which("diamond")
    or not shutil.which("taxonkit"),
    reason="diamond and taxonkit required",
)


# ============================================================
# FIXTURES
# ============================================================

@pytest.fixture
def case(tmp_path, monkeypatch):

    sample = tmp_path / "sample01"

    assembly = sample / "assemble"
    assembly.mkdir(parents=True)

    contigs = assembly / "contigs.fasta"

    contigs.write_text(
        ">contig_A\n" + "ACGT" * 300 + "\n"
    )

    database = tmp_path / "viral.dmnd"

    database.write_bytes(
        b"controlled-diamond-database-v1"
    )

    taxdump = tmp_path / "taxdump"
    taxdump.mkdir()

    (taxdump / "nodes.dmp").write_text(
        "1\t|\t1\t|\tno rank\t|\t\t|\n"
        "2\t|\t1\t|\tsuperkingdom\t|\t\t|\n"
        "10\t|\t2\t|\tfamily\t|\t\t|\n"
        "11\t|\t10\t|\tgenus\t|\t\t|\n"
    )

    (taxdump / "names.dmp").write_text(
        "1\t|\troot\t|\t\t|\tscientific name\t|\n"
        "2\t|\tViruses\t|\t\t|\tscientific name\t|\n"
        "10\t|\tFamilyA\t|\t\t|\tscientific name\t|\n"
        "11\t|\tGenusA1\t|\t\t|\tscientific name\t|\n"
    )

    (taxdump / "merged.dmp").touch()
    (taxdump / "delnodes.dmp").touch()

    cfg = Config.model_validate({
        "databases": {
            "viral_protein": database,
            "taxdump": taxdump,
        },
        "cache": {
            "enabled": True,
            "fingerprint_mode": "sha256",
            "verify_outputs": True,
        },
    })

    state = {
        "diamond_calls": [],
        "diamond_failure": False,
        "diamond_missing_output": False,
        "no_hits": False,
    }

    def fake_diamond(cmd, **kwargs):

        assert cmd[:2] == [
            "diamond",
            "blastx",
        ]

        state["diamond_calls"].append(
            list(cmd)
        )

        if state["diamond_failure"]:
            raise ToolError(
                "Injected DIAMOND failure"
            )

        if state["diamond_missing_output"]:
            return

        output = Path(
            cmd[cmd.index("-o") + 1]
        )

        query = Path(
            cmd[cmd.index("-q") + 1]
        )

        if state["no_hits"]:

            output.write_text("")

            return

        sequences = classify.read_fasta(query)

        rows = []

        for contig, seq in sequences.items():

            length = len(seq)

            rows.append([
                contig,
                "protein_A",
                "95",
                "300",
                "1",
                str(min(900, length)),
                str(length),
                "500",
                "1e-100",
                "11",
            ])

        output.write_text(
            "".join(
                "\t".join(row) + "\n"
                for row in rows
            )
        )

    monkeypatch.setattr(
        classify,
        "run",
        fake_diamond,
    )

    return {
        "cfg": cfg,
        "sample": sample,
        "output": sample / "classify",
        "contigs": contigs,
        "database": database,
        "taxdump": taxdump,
        "state": state,
    }


def execute(case, *, force=False, cfg=None):

    classify.run_classify(
        cfg or case["cfg"],
        case["sample"],
        2,
        force=force,
    )


def calls(case):

    return len(
        case["state"]["diamond_calls"]
    )


def cache_record(case):

    return json.loads(
        (
            case["output"] / ".cache.json"
        ).read_text()
    )


def read_taxonomy(case):

    with (
        case["output"] / "taxonomy.tsv"
    ).open(newline="") as handle:

        return list(
            csv.DictReader(
                handle,
                delimiter="\t",
            )
        )


def assert_success(case):

    out = case["output"]

    assert (out / ".done").is_file()

    assert (out / ".cache.json").is_file()

    assert (out / "taxonomy.tsv").is_file()


def assert_failed(case):

    out = case["output"]

    assert not (out / ".done").exists()

    assert not (out / ".cache.json").exists()


def snapshot(path):

    return {
        "bytes": path.read_bytes(),
        "mtime_ns": path.stat().st_mtime_ns,
    }


# ============================================================
# CLS-TXN-01
# ============================================================

def test_first_transaction(case):

    execute(case)

    assert_success(case)

    assert calls(case) == 1

    rows = read_taxonomy(case)

    assert len(rows) == 1

    assert rows[0]["contig"] == "contig_A"
    assert rows[0]["taxid"] == "11"
    assert rows[0]["name"] == "GenusA1"
    assert rows[0]["tier"] == "close"

    assert (
        case["output"] / "diamond.tsv"
    ).is_file()


# ============================================================
# CLS-TXN-02
# ============================================================

def test_identical_execution_uses_cache(
    case,
    monkeypatch,
):

    execute(case)

    taxonomy = case["output"] / "taxonomy.tsv"
    diamond = case["output"] / "diamond.tsv"

    before_taxonomy = snapshot(taxonomy)
    before_diamond = snapshot(diamond)
    before_cache = cache_record(case)

    def unexpected(*args, **kwargs):

        pytest.fail(
            "Scientific computation executed on cache hit"
        )

    monkeypatch.setattr(
        classify,
        "taxonkit",
        unexpected,
    )

    monkeypatch.setattr(
        classify,
        "validate_classify_resources",
        unexpected,
    )

    execute(case)

    assert calls(case) == 1

    assert snapshot(taxonomy) == before_taxonomy
    assert snapshot(diamond) == before_diamond
    assert cache_record(case) == before_cache

    assert_success(case)


# ============================================================
# CLS-TXN-03
# ============================================================

def test_modified_contigs_trigger_recomputation(case):

    execute(case)

    first = cache_record(case)

    with case["contigs"].open("a") as handle:

        handle.write(
            ">contig_B\n" + "TGCA" * 300 + "\n"
        )

    execute(case)

    assert calls(case) == 2

    assert len(read_taxonomy(case)) == 2

    assert cache_record(case) != first

    assert_success(case)


# ============================================================
# CLS-TXN-04
# ============================================================

def test_modified_diamond_database_invalidates_cache(case):

    execute(case)

    first = cache_record(case)

    with case["database"].open("ab") as handle:

        handle.write(b"-updated")

    execute(case)

    assert calls(case) == 2

    assert cache_record(case) != first

    assert_success(case)


# ============================================================
# CLS-TXN-05
# ============================================================

def test_modified_taxdump_invalidates_cache(case):

    execute(case)

    names = case["taxdump"] / "names.dmp"

    names.write_text(
        names.read_text().replace(
            "GenusA1",
            "GenusA1Updated",
        )
    )

    execute(case)

    assert calls(case) == 2

    assert (
        read_taxonomy(case)[0]["name"]
        == "GenusA1Updated"
    )

    assert_success(case)


# ============================================================
# CLS-TXN-06
# ============================================================

def test_classify_parameter_change_invalidates_cache(case):

    execute(case)

    cfg = case["cfg"].model_copy(deep=True)

    cfg.classify.evalue = 1e-20

    execute(case, cfg=cfg)

    assert calls(case) == 2

    cmd = case["state"]["diamond_calls"][-1]

    assert float(
        cmd[cmd.index("-e") + 1]
    ) == 1e-20

    assert_success(case)


# ============================================================
# CLS-TXN-07
# ============================================================

def test_unrelated_assembly_parameter_preserves_cache(case):

    execute(case)

    first = cache_record(case)

    cfg = case["cfg"].model_copy(deep=True)

    cfg.assemble.min_identity = 0.95

    execute(case, cfg=cfg)

    assert calls(case) == 1

    assert cache_record(case) == first


# ============================================================
# CLS-TXN-08
# ============================================================

def test_missing_taxonomy_triggers_recomputation(case):

    execute(case)

    taxonomy = case["output"] / "taxonomy.tsv"

    expected = taxonomy.read_bytes()

    taxonomy.unlink()

    execute(case)

    assert calls(case) == 2

    assert taxonomy.read_bytes() == expected

    assert_success(case)


# ============================================================
# CLS-TXN-09
# ============================================================

def test_modified_diamond_output_triggers_recomputation(case):

    execute(case)

    raw = case["output"] / "diamond.tsv"

    expected = raw.read_bytes()

    raw.write_text(
        "corrupted scientific output\n"
    )

    execute(case)

    assert calls(case) == 2

    assert raw.read_bytes() == expected

    assert_success(case)


# ============================================================
# CLS-TXN-10
# ============================================================

def test_nonempty_to_empty_assembly_removes_stale_diamond(
    case,
):

    execute(case)

    raw = case["output"] / "diamond.tsv"

    assert raw.is_file()

    case["contigs"].write_text("")

    execute(case)

    assert calls(case) == 1

    assert not raw.exists()

    assert read_taxonomy(case) == []

    assert_success(case)

    first = cache_record(case)

    execute(case)

    assert calls(case) == 1

    assert cache_record(case) == first

    assert not raw.exists()


# ============================================================
# CLS-TXN-11
# ============================================================

def test_no_hits_result_is_cacheable(case):

    case["state"]["no_hits"] = True

    execute(case)

    raw = case["output"] / "diamond.tsv"

    assert raw.is_file()
    assert raw.stat().st_size == 0

    row = read_taxonomy(case)[0]

    assert row["taxid"] == "0"
    assert row["tier"] == "unclassified"

    execute(case)

    assert calls(case) == 1

    assert_success(case)


# ============================================================
# CLS-TXN-12
# ============================================================

def test_diamond_failure_invalidates_completion(case):

    execute(case)

    case["state"]["diamond_failure"] = True

    with pytest.raises(
        ToolError,
        match="Injected DIAMOND failure",
    ):

        execute(case, force=True)

    assert calls(case) == 2

    assert_failed(case)

    assert not (
        case["output"] / "taxonomy.tsv"
    ).exists()

    assert not (
        case["output"] / "diamond.tsv"
    ).exists()


# ============================================================
# CLS-TXN-13
# ============================================================

def test_taxonkit_failure_invalidates_completion(
    case,
    monkeypatch,
):

    execute(case)

    def failing_taxonkit(*args, **kwargs):

        raise ToolError(
            "Injected TaxonKit failure"
        )

    monkeypatch.setattr(
        classify,
        "taxonkit",
        failing_taxonkit,
    )

    with pytest.raises(
        ToolError,
        match="Injected TaxonKit failure",
    ):

        execute(case, force=True)

    assert calls(case) == 2

    assert_failed(case)

    assert not (
        case["output"] / "taxonomy.tsv"
    ).exists()


# ============================================================
# CLS-TXN-14
# ============================================================

def test_recovery_after_failed_transaction(case):

    execute(case)

    original = (
        case["output"] / "taxonomy.tsv"
    ).read_bytes()

    case["state"]["diamond_failure"] = True

    with pytest.raises(ToolError):

        execute(case, force=True)

    assert_failed(case)

    case["state"]["diamond_failure"] = False

    execute(case)

    assert calls(case) == 3

    assert (
        case["output"] / "taxonomy.tsv"
    ).read_bytes() == original

    assert_success(case)


# ============================================================
# CLS-TXN-15
# ============================================================

def test_force_recomputes_valid_cache(case):

    execute(case)

    before = (
        case["output"] / "taxonomy.tsv"
    ).read_bytes()

    execute(case, force=True)

    assert calls(case) == 2

    assert (
        case["output"] / "taxonomy.tsv"
    ).read_bytes() == before

    assert_success(case)


# ============================================================
# CLS-TXN-16
# ============================================================

def test_recomputation_preserves_user_files(case):

    execute(case)

    out = case["output"]

    notes = out / "research-notes.txt"

    notes.write_text(
        "Manually curated taxonomic observations\n"
    )

    directory = out / "manual-review"

    directory.mkdir()

    curated = directory / "curated.tsv"

    curated.write_text(
        "contig_A\tmanually reviewed\n"
    )

    before_notes = snapshot(notes)
    before_curated = snapshot(curated)

    execute(case, force=True)

    assert snapshot(notes) == before_notes
    assert snapshot(curated) == before_curated

    assert calls(case) == 2

    assert_success(case)


# ============================================================
# CLS-TXN-18
# ============================================================

@pytest.mark.parametrize(
    "filename",
    ["nodes.dmp", "names.dmp"],
)
def test_malformed_taxdump_cannot_commit_transaction(
    case,
    filename,
):

    execute(case)

    reference = case["taxdump"] / filename

    original = reference.read_bytes()

    reference.write_text(
        "invalid taxonomy record\n"
    )

    with pytest.raises(
        ToolError,
        match="Invalid Classify resources",
    ):

        execute(case)

    # Validation must fail before DIAMOND execution.
    assert calls(case) == 1

    assert_failed(case)

    assert not (
        case["output"] / "taxonomy.tsv"
    ).exists()

    reference.write_bytes(original)

    execute(case)

    assert calls(case) == 2

    assert_success(case)

    assert (
        read_taxonomy(case)[0]["taxid"]
        == "11"
    )


# ============================================================
# CLS-TXN-19
# ============================================================

def test_diamond_without_expected_output_is_failure(case):

    execute(case)

    case["state"]["diamond_missing_output"] = True

    with pytest.raises(
        ToolError,
        match="DIAMOND did not produce",
    ):

        execute(case, force=True)

    assert calls(case) == 2

    assert_failed(case)


# ============================================================
# CLS-TXN-20
# ============================================================

def test_cache_disabled_always_recomputes(case):

    cfg = case["cfg"].model_copy(deep=True)

    cfg.cache.enabled = False

    execute(case, cfg=cfg)

    execute(case, cfg=cfg)

    assert calls(case) == 2

    assert (
        case["output"] / "taxonomy.tsv"
    ).is_file()

    assert (
        case["output"] / ".done"
    ).is_file()

    assert not (
        case["output"] / ".cache.json"
    ).exists()


# ============================================================
# CACHE DECISION INTEGRITY
# ============================================================

def cache_decision(case, cfg=None, software_provider=None):

    from plantvirome.cache import validate_cache
    from plantvirome.software_identity import build_software_identity

    cfg = cfg or case["cfg"]

    return validate_cache(
        "classify",
        cfg,
        sampledir=case["sample"],
        threads=2,
        software_provider=(
            software_provider or build_software_identity
        ),
        require_provenance=cfg.provenance.enabled,
    )


def test_committed_transaction_has_valid_cache_decision(case):

    execute(case)

    result = cache_decision(case)

    assert result.hit

    assert not result.blocking


def test_contig_change_has_input_changed_decision(case):

    execute(case)

    with case["contigs"].open("a") as handle:

        handle.write(
            ">contig_B\n" + "TGCA" * 300 + "\n"
        )

    result = cache_decision(case)

    assert not result.hit

    assert not result.blocking

    assert result.code == "INPUT_CHANGED"

    execute(case)

    assert calls(case) == 2

    assert cache_decision(case).hit


@pytest.mark.parametrize(
    "resource",
    ["diamond", "taxdump"],
)
def test_resource_change_has_database_changed_decision(
    case,
    resource,
):

    execute(case)

    if resource == "diamond":

        with case["database"].open("ab") as handle:

            handle.write(b"-updated")

    else:

        names = case["taxdump"] / "names.dmp"

        names.write_text(
            names.read_text().replace(
                "GenusA1",
                "GenusA1Updated",
            )
        )

    result = cache_decision(case)

    assert not result.hit

    assert not result.blocking

    assert result.code == "DATABASE_CHANGED"

    execute(case)

    assert calls(case) == 2

    assert cache_decision(case).hit


def test_classify_change_has_config_changed_decision(case):

    execute(case)

    cfg = case["cfg"].model_copy(deep=True)

    cfg.classify.evalue = 1e-20

    result = cache_decision(case, cfg)

    assert not result.hit

    assert not result.blocking

    assert result.code == "CONFIG_CHANGED"

    execute(case, cfg=cfg)

    assert calls(case) == 2

    assert cache_decision(case, cfg).hit


def test_independent_config_change_is_cache_hit(case):

    execute(case)

    cfg = case["cfg"].model_copy(deep=True)

    cfg.assemble.min_identity = 0.95

    result = cache_decision(case, cfg)

    assert result.hit

    assert not result.blocking

    execute(case, cfg=cfg)

    assert calls(case) == 1


# ============================================================
# CLS-TXN-17: SOFTWARE IDENTITY
# ============================================================

def test_software_identity_change_invalidates_classify_cache(
    case,
):

    import copy

    from plantvirome.software_identity import build_software_identity

    execute(case)

    assert cache_decision(case).hit

    def modified_software_identity(*args, **kwargs):

        identity = copy.deepcopy(
            build_software_identity(*args, **kwargs)
        )

        identity["synthetic_validation_marker"] = (
            "modified-classify-software-identity"
        )

        return identity

    result = cache_decision(
        case,
        software_provider=modified_software_identity,
    )

    assert not result.hit

    assert not result.blocking

    assert result.code == "SOFTWARE_CHANGED"

    # The injected provider must not modify the actual cache.
    assert cache_decision(case).hit

    assert calls(case) == 1


# ============================================================
# QUARANTINE SCIENTIFIC INTEGRITY
# ============================================================

def quarantine_attempts(case):

    return sorted(
        (case["output"] / ".quarantine").glob("attempt-*")
    )


def scientific_snapshot(case):

    return {
        name: snapshot(case["output"] / name)
        for name in (
            "taxonomy.tsv",
            "diamond.tsv",
        )
    }


def assert_archived_snapshot(archive, expected):

    for name, original in expected.items():

        path = archive / name

        assert path.is_file()

        assert snapshot(path) == original


@pytest.mark.parametrize(
    "failure",
    ["diamond", "taxonkit", "invalid_nodes"],
)
def test_failure_preserves_previous_scientific_outputs(
    case,
    monkeypatch,
    failure,
):

    execute(case)

    original = scientific_snapshot(case)

    assert not quarantine_attempts(case)

    if failure == "diamond":

        case["state"]["diamond_failure"] = True

        message = "Injected DIAMOND failure"

    elif failure == "taxonkit":

        def fail_taxonkit(*args, **kwargs):

            raise ToolError(
                "Injected TaxonKit failure"
            )

        monkeypatch.setattr(
            classify,
            "taxonkit",
            fail_taxonkit,
        )

        message = "Injected TaxonKit failure"

    else:

        nodes = case["taxdump"] / "nodes.dmp"

        nodes.write_text(
            "invalid taxonomy record\n"
        )

        message = "Invalid Classify resources"

    with pytest.raises(
        ToolError,
        match=message,
    ):

        execute(case, force=True)

    assert_failed(case)

    attempts = quarantine_attempts(case)

    assert len(attempts) == 1

    assert_archived_snapshot(
        attempts[0],
        original,
    )

    assert not (
        case["output"] / "taxonomy.tsv"
    ).exists()


def test_success_discards_current_quarantine(case):

    execute(case)

    original = scientific_snapshot(case)

    execute(case, force=True)

    assert_success(case)

    assert not quarantine_attempts(case)

    for name, previous in original.items():

        assert (
            case["output"] / name
        ).read_bytes() == previous["bytes"]


def test_recovery_preserves_older_failed_quarantine(case):

    execute(case)

    original = scientific_snapshot(case)

    case["state"]["diamond_failure"] = True

    with pytest.raises(
        ToolError,
        match="Injected DIAMOND failure",
    ):

        execute(case, force=True)

    assert_failed(case)

    previous = quarantine_attempts(case)

    assert len(previous) == 1

    assert_archived_snapshot(
        previous[0],
        original,
    )

    case["state"]["diamond_failure"] = False

    execute(case)

    assert_success(case)

    assert quarantine_attempts(case) == previous

    assert_archived_snapshot(
        previous[0],
        original,
    )

    for name, archived in original.items():

        assert (
            case["output"] / name
        ).read_bytes() == archived["bytes"]


# ============================================================
# RESOURCE STABILITY DURING EXECUTION
# ============================================================

@pytest.mark.parametrize(
    "resource",
    ["diamond", "taxdump"],
)
def test_database_mutation_during_execution_prevents_commit(
    case,
    monkeypatch,
    resource,
):

    from plantvirome.execution import InputChangedError

    original_run = classify.run

    def mutate_during_diamond(cmd, **kwargs):

        original_run(cmd, **kwargs)

        if resource == "diamond":

            with case["database"].open("ab") as handle:

                handle.write(
                    b"-modified-during-execution"
                )

        else:

            names = case["taxdump"] / "names.dmp"

            names.write_text(
                names.read_text().replace(
                    "GenusA1",
                    "GenusA1Updated",
                )
            )

    monkeypatch.setattr(
        classify,
        "run",
        mutate_during_diamond,
    )

    with pytest.raises(InputChangedError):

        execute(case)

    assert calls(case) == 1

    assert_failed(case)


def test_empty_assembly_can_transition_back_to_nonempty(case):

    case["contigs"].write_text("")

    execute(case)

    assert_success(case)

    assert read_taxonomy(case) == []

    assert calls(case) == 0

    assert not (
        case["output"] / "diamond.tsv"
    ).exists()

    case["contigs"].write_text(
        ">contig_A\n" + "ACGT" * 300 + "\n"
    )

    result = cache_decision(case)

    assert result.code == "INPUT_CHANGED"

    execute(case)

    assert calls(case) == 1

    assert_success(case)

    assert (
        case["output"] / "diamond.tsv"
    ).is_file()

    rows = read_taxonomy(case)

    assert len(rows) == 1

    assert rows[0]["taxid"] == "11"

    assert cache_decision(case).hit
