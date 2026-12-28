import os
import sys
import time

import pytest

from qcengine import util
from qcengine.exceptions import InputError
from qcengine.testing import schema_versions2


def test_model_wrapper(schema_versions2):
    models, _, _ = schema_versions2

    with pytest.raises(InputError):
        util.model_wrapper({"bad": "yup"}, models.AtomicInput)


def test_compute_wrapper_capture():

    oldout = id(sys.stdout)
    with util.compute_wrapper(capture_output=True):

        assert id(sys.stdout) != id(oldout)

    assert id(sys.stdout) == oldout


def test_compute_wrapper_capture_exception():

    oldout = id(sys.stdout)
    with util.compute_wrapper(capture_output=True) as metadata:

        assert id(sys.stdout) != id(oldout)

        raise KeyError("Hello there!")

    assert id(sys.stdout) == oldout

    assert metadata["success"] is False
    assert metadata["error_type"] == "unknown_error"


def test_terminate():

    t = time.time()
    with util.popen(["sleep", "30"]) as proc:

        util.terminate_process(proc["proc"])

    assert (time.time() - t) < 1


def test_tmpdir():

    with util.temporary_directory(child="this") as tmpdir:
        assert str(tmpdir).split(os.path.sep)[-1] == "this"

    with util.temporary_directory() as parentdir:
        with util.temporary_directory(parent=parentdir, child="this") as tmpdir:
            assert str(tmpdir).split(os.path.sep)[-1] == "this"
            assert str(tmpdir).rsplit(os.path.sep, 1)[0] == str(parentdir)

    with util.temporary_directory(suffix="this") as tmpdir:
        assert str(tmpdir).split(os.path.sep)[-1].endswith("this")


def test_disk_files():

    infiles = {"thing1": "hello", "thing2": "world", "other": "everyone"}
    outfiles = {"thing*": None, "other": None}
    with util.temporary_directory(suffix="this") as tmpdir:
        with util.disk_files(infiles=infiles, outfiles=outfiles, cwd=tmpdir):
            pass

    assert outfiles.keys() == {"thing*", "other"}
    assert outfiles["thing*"]["thing1"] == "hello"
    assert outfiles["other"] == "everyone"


def test_popen_tee_output(capsys):
    # Test without passing
    with util.popen(["echo", "hello"]) as proc:
        proc["proc"].wait()
    assert proc["stdout"].strip() == "hello"

    # Test with passing
    with util.popen(["echo", "hello"], pass_output_forward=True) as proc:
        proc["proc"].wait()
    assert proc["stdout"] == "hello\n"
    captured = capsys.readouterr()
    assert captured.out == "hello\n"


@pytest.mark.parametrize("convert_version", [-1, 1, 2])
@pytest.mark.parametrize("return_dict", [False, True])
def test_handle_output_metadata_preserves_failed_operation_extras(schema_versions2, convert_version, return_dict):
    models, _, _ = schema_versions2
    extras = {"qcvars": {"energy": -1.0}, "note": "kept"}
    failed = models.FailedOperation(
        id="fail-123",
        input_data={"molecule": {"symbols": ["H", "H"], "geometry": [0, 0, 0, 0, 0, 2]}},
        error={"error_type": "unknown_error", "error_message": "calculation failed"},
        extras=extras,
    )
    metadata = {"stdout": "out", "stderr": "err", "success": True, "wall_time": 0.1, "retries": 0}

    result = util.handle_output_metadata(
        failed, metadata, raise_error=False, return_dict=return_dict, convert_version=convert_version
    )

    if return_dict:
        assert result["success"] is False
        assert result["extras"] == extras
        assert result["id"] == "fail-123"
    else:
        assert result.success is False
        assert result.extras == extras
        assert result.id == "fail-123"


@pytest.mark.parametrize("convert_version", [-1, 1, 2])
@pytest.mark.parametrize("return_dict", [False, True])
def test_handle_output_metadata_preserves_failed_operation_dict_extras(convert_version, return_dict):
    extras = {"tag": "from-dict", "attempt": 2}
    failed_dict = {
        "id": "dict-fail-42",
        "input_data": {"a": 1},
        "success": False,
        "error": {"error_type": "unknown_error", "error_message": "boom"},
        "extras": extras,
    }
    metadata = {"stdout": None, "stderr": None, "success": True, "wall_time": 0.1, "retries": 0}

    result = util.handle_output_metadata(
        failed_dict, metadata, raise_error=False, return_dict=return_dict, convert_version=convert_version
    )

    if return_dict:
        assert result["success"] is False
        assert result["extras"] == extras
        assert result["id"] == "dict-fail-42"
        if convert_version >= 2:
            assert result["input_data"] == {"a": 1}
    else:
        assert result.success is False
        assert result.extras == extras
        assert result.id == "dict-fail-42"
        if convert_version >= 2:
            assert result.input_data == {"a": 1}


@pytest.mark.parametrize("convert_version", [-1, 1, 2])
def test_handle_output_metadata_atomic_input_failure_keeps_input_extras(schema_versions2, convert_version):
    models, _, _ = schema_versions2
    if models.__name__.endswith("v1"):
        inp = models.AtomicInput(
            molecule={"symbols": ["H", "H"], "geometry": [0, 0, 0, 0, 0, 2]},
            driver="energy",
            model={"method": "hf", "basis": "sto-3g"},
            extras={"input_only": True},
        )
    else:
        inp = models.AtomicInput(
            molecule={"symbols": ["H", "H"], "geometry": [0, 0, 0, 0, 0, 2]},
            specification={
                "driver": "energy",
                "model": {"method": "hf", "basis": "sto-3g"},
                "extras": {"input_only": True},
            },
        )
    metadata = {
        "stdout": None,
        "stderr": None,
        "success": False,
        "error_type": "input_error",
        "error_message": "bad input",
        "wall_time": 0.1,
        "retries": 0,
    }

    result = util.handle_output_metadata(
        inp, metadata, raise_error=False, return_dict=False, convert_version=convert_version
    )

    assert result.success is False
    assert result.extras == {}
