import inference


def test_version():
    """Check to see that we can get the package version"""
    assert inference.__version__ is not None
