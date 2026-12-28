> Historical local validation prior to the server run. See [current server validation](../docs/VALIDATION.md). Raw local logs are not included in this publication candidate.

# Local validation

Core tests executed under Python 3.13.5 on Linux; 34/34 passed (see unit_tests.log). The deterministic example passed its truth assertions: 10 input records, 6 candidate sites, 3 retained (10,20,90), 17 complete calls and 7 masked/missing calls among 24 candidate genotypes. Output checksums verified. Synthetic data only. BCFtools was not available locally; optional BGZF/CSI and external interoperability, Conda resolution, GitHub Actions, public datasets and performance remain untested. No repository has been published.
