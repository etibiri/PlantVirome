"""Tests for structured execution lifecycle events."""

import json

from datetime import datetime

import pytest

from plantvirome.execution_events import (
    EXECUTION_EVENT_SCHEMA_VERSION,
    ExecutionEvent,
    ExecutionEventType,
    NullObserver,
    emit_event,
)


# ============================================================
# EVENT SCHEMA
# ============================================================

@pytest.mark.parametrize(
    "event_type",
    list(ExecutionEventType),
)
def test_event_types(event_type, tmp_path):

    event = ExecutionEvent(
        event_type=event_type,
        step="qc",
        attempt_id="attempt-001",
        output_directory=tmp_path,
    )

    assert event.event_type == event_type

    assert (
        event.schema_version
        == EXECUTION_EVENT_SCHEMA_VERSION
    )


def test_event_timestamp(tmp_path):

    event = ExecutionEvent(
        event_type=ExecutionEventType.STARTED,
        step="qc",
        attempt_id="attempt-001",
        output_directory=tmp_path,
    )

    timestamp = datetime.fromisoformat(
        event.timestamp
    )

    assert timestamp.tzinfo is not None


def test_event_serialization(tmp_path):

    event = ExecutionEvent(
        event_type=ExecutionEventType.DECISION,
        step="qc",
        attempt_id="attempt-001",
        output_directory=tmp_path,
        payload={
            "code": "CACHE_MISSING",
            "hit": False,
        },
    )

    data = event.to_dict()

    assert data["event_type"] == "decision"

    assert data["step"] == "qc"

    assert data["attempt_id"] == "attempt-001"

    assert data["payload"]["hit"] is False

    assert json.loads(
        json.dumps(data)
    ) == data


def test_event_payload_defaults(tmp_path):

    event = ExecutionEvent(
        event_type=ExecutionEventType.STARTED,
        step="qc",
        attempt_id="attempt-001",
        output_directory=tmp_path,
    )

    assert event.payload == {}


def test_event_payload_independence(tmp_path):

    first = ExecutionEvent(
        event_type=ExecutionEventType.STARTED,
        step="qc",
        attempt_id="a",
        output_directory=tmp_path,
    )

    second = ExecutionEvent(
        event_type=ExecutionEventType.STARTED,
        step="qc",
        attempt_id="b",
        output_directory=tmp_path,
    )

    assert first.payload is not second.payload


# ============================================================
# OBSERVER DISPATCH
# ============================================================

def test_observer_receives_event(tmp_path):

    events = []

    event = emit_event(
        events.append,

        event_type=ExecutionEventType.STARTED,

        step="qc",

        attempt_id="attempt-001",

        output_directory=tmp_path,
    )

    assert len(events) == 1

    assert events[0] is event


def test_missing_observer(tmp_path):

    event = emit_event(
        None,

        event_type=ExecutionEventType.STARTED,

        step="qc",

        attempt_id="attempt-001",

        output_directory=tmp_path,
    )

    assert (
        event.event_type
        == ExecutionEventType.STARTED
    )


def test_null_observer(tmp_path):

    event = emit_event(
        NullObserver(),

        event_type=ExecutionEventType.STARTED,

        step="qc",

        attempt_id="attempt-001",

        output_directory=tmp_path,
    )

    assert event.step == "qc"


def test_observer_failure_is_propagated(tmp_path):

    def fail(event):

        raise OSError(
            "Cannot persist provenance"
        )

    with pytest.raises(
        OSError,
        match="Cannot persist provenance",
    ):

        emit_event(
            fail,

            event_type=ExecutionEventType.VALIDATED,

            step="qc",

            attempt_id="attempt-001",

            output_directory=tmp_path,
        )


def test_dispatch_copies_payload(tmp_path):

    payload = {
        "code": "CACHE_HIT",
    }

    event = emit_event(
        None,

        event_type=ExecutionEventType.DECISION,

        step="qc",

        attempt_id="attempt-001",

        output_directory=tmp_path,

        payload=payload,
    )

    payload["code"] = "CHANGED"

    assert (
        event.payload["code"]
        == "CACHE_HIT"
    )
