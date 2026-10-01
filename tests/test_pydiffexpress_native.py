import numpy as np
import pandas as pd
from anndata import AnnData


def test_diffexpress_analyzer_dispatches_requested_size_factor(monkeypatch):
    from pyseqrna.modules.diffexp.pydiffexpress.core.pipeline import DiffExpressAnalyzer
    from pyseqrna.modules.diffexp.pydiffexpress import hypothesis_testing, normalization

    requested = []

    class DummyNormalizer:
        def fit(self, dataset):
            requested.append(self.strategy)
            n_samples, n_genes = dataset.counts.shape
            dataset.size_factors = np.ones(n_samples)
            dataset._adata.obs["size_factors"] = np.ones(n_samples)
            dataset._adata.var["base_mean"] = np.ones(n_genes)
            dataset._adata.var["base_variance"] = np.ones(n_genes)
            dataset._adata.layers["normalized_counts"] = np.asarray(dataset.counts, dtype=float)

    def fake_create_normalizer(strategy):
        normalizer = DummyNormalizer()
        normalizer.strategy = strategy
        return normalizer

    class DummyWaldAnalyzer:
        def __init__(self, **kwargs):
            pass

        def fit(self, data, design_matrix):
            return self

        def update_data(self, data):
            data.uns["analysis_results"] = self.get_results()

        def get_results(self):
            return {"metadata": {}}

    monkeypatch.setattr(normalization, "create_normalizer", fake_create_normalizer)
    monkeypatch.setattr(hypothesis_testing, "WaldTestAnalyzer", DummyWaldAnalyzer)

    for sf_type, expected in [
        ("ratio", "median_ratio"),
        ("poscounts", "poscounts"),
        ("iterate", "iterative"),
    ]:
        adata = AnnData(
            X=np.array([[10, 0, 5], [20, 2, 3], [8, 1, 9]], dtype=float),
            obs=pd.DataFrame(index=["S1", "S2", "S3"]),
            var=pd.DataFrame(index=["G1", "G2", "G3"]),
        )
        adata.var["dispersion"] = np.array([0.1, 0.2, 0.3])
        adata.obsm["design"] = np.ones((3, 1))

        DiffExpressAnalyzer(sf_type=sf_type, quiet=True).fit(adata)
        assert requested[-1] == expected


def test_results_extractor_uses_first_biological_coefficient_by_default():
    from pyseqrna.modules.diffexp.pydiffexpress.results.extraction import ResultsExtractor

    adata = AnnData(
        X=np.ones((2, 2)),
        obs=pd.DataFrame(index=["S1", "S2"]),
        var=pd.DataFrame({"base_mean": [10.0, 20.0]}, index=["G1", "G2"]),
    )
    adata.uns["analysis_results"] = {
        "p_values": np.array([[0.90, 0.01], [0.80, 0.03]]),
        "wald_statistics": np.array([[0.10, 4.00], [0.20, 2.50]]),
    }

    results = ResultsExtractor().get_all_results(adata)

    assert results.loc["G1", "pvalue"] == 0.01
    assert results.loc["G1", "stat"] == 4.00


def test_results_extractor_bh_adjustment_is_monotone():
    from pyseqrna.modules.diffexp.pydiffexpress.results.extraction import ResultsExtractor

    pvalues = np.array([0.01, 0.04, 0.03])
    adjusted = ResultsExtractor()._calculate_adjusted_pvalues(pvalues)

    assert np.allclose(adjusted, np.array([0.03, 0.04, 0.04]))
    sorted_adjusted = adjusted[np.argsort(pvalues)]
    assert np.all(np.diff(sorted_adjusted) >= 0)


def test_tmm_lrt_ave_log_cpm_uses_estimated_dispersions(monkeypatch, tmp_path):
    from pyseqrna.modules.diffexp.pydiffexpress.backends import tmm_lrt

    calls = []

    class FakeAdata:
        def __init__(self):
            self.obs_names = np.array(["S1", "S2", "S3", "S4"])
            self.var_names = np.array(["G1", "G2"])
            self.var = pd.DataFrame(index=self.var_names)
            self.uns = {"design_columns": ["condition_B_vs_A"]}

    class FakeDataset:
        def __init__(self, counts, sample_metadata, gene_column, design_column):
            self.counts = counts.drop(columns=[gene_column]).to_numpy(dtype=float).T
            self.sample_metadata = sample_metadata
            self._adata = FakeAdata()
            self.n_genes = self.counts.shape[1]
            self.var_names = self._adata.var_names

        def diffexpress(self, **kwargs):
            self._adata.var["dispersion"] = np.array([0.20, 0.40])

    class FakeNormalizer:
        size_factors = np.ones(4)

        def fit(self, dataset):
            return self

    class FakeDispersionEstimator:
        def fit(self, dataset, ave_log_cpm, seed_dispersions):
            return pd.DataFrame(
                {
                    "common_dispersion": [0.50, 0.50],
                    "trended_dispersion": [0.60, 0.80],
                    "tagwise_dispersion": [0.70, 0.90],
                }
            )

    class FakeContrastTester:
        def fit_full_model(self, **kwargs):
            return {}

        def score_contrast(self, fit_results, comparison):
            return {"LR": np.array([1.0, 2.0]), "pvalue": np.array([0.5, 0.25])}

    def fake_ave_log_cpm(counts, lib_size, prior_count=2.0, dispersion=0.05):
        calls.append(np.asarray(dispersion, dtype=float).copy())
        return np.array([1.0, 2.0])

    monkeypatch.setattr(tmm_lrt, "ExpressionDataset", FakeDataset)
    monkeypatch.setattr(tmm_lrt, "TMMFactorNormalizer", lambda: FakeNormalizer())
    monkeypatch.setattr(tmm_lrt, "TagwiseDispersionEstimator", lambda: FakeDispersionEstimator())
    monkeypatch.setattr(tmm_lrt, "LRTContrastTester", lambda: FakeContrastTester())
    monkeypatch.setattr(tmm_lrt, "ave_log_cpm", fake_ave_log_cpm)

    counts = pd.DataFrame(
        {
            "Gene": ["G1", "G2"],
            "S1": [10, 20],
            "S2": [12, 18],
            "S3": [30, 5],
            "S4": [28, 7],
        }
    )
    samples = pd.DataFrame({"sample": ["S1", "S2", "S3", "S4"], "condition": ["A", "A", "B", "B"]})

    tmm_lrt.TMMLRTBackend().run_snapshot(
        counts=counts,
        samples=samples,
        outdir=tmp_path,
        comparisons=["B-A"],
        dispersion="tagwise",
    )

    assert np.allclose(calls[0], np.array([0.20, 0.40]))
    assert np.allclose(calls[1], np.array([0.70, 0.90]))
