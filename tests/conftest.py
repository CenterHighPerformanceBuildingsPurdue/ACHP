def pytest_configure(config):
    config.addinivalue_line("markers", "slow: full cycle solves (deselect with -m 'not slow')")
