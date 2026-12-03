"""Integration check for the actual installed CPU scientific stack."""

from scripts.check_environment import check_environment


def test_cpu_scientific_stack():
    result = check_environment()
    assert result["status"] == "passed"
    assert result["torch_cuda_build"] is None
    assert result["torch_device"] == "cpu"
