"""CraftGRN: per-TF binding-site prediction from ATAC / DNase / H3K27ac peaks and sequence (Module 1, CraftTFBS)."""

import contextlib

__version__ = "0.3.1"

from craftgrn.core.object import CraftGRN, create_craftgrn_object, load_craftgrn_object, summarize_object  # noqa: E402
from craftgrn.tfbs.choose import list_tfbs_models  # noqa: E402
from craftgrn.tfbs.export import export_tfbs  # noqa: E402
from craftgrn.tfbs.predict import predict_tfbs  # noqa: E402
from craftgrn.tfbs.registry import download_tfbs_models  # noqa: E402
from craftgrn.tfbs.store import remove_tfbs_model  # noqa: E402
from craftgrn.tfbs.tf_names import supported_tfs  # noqa: E402
from craftgrn.tfbs.train import TrainingConfig, evaluate_tfbs, train_local_tfbs_model  # noqa: E402

__all__ = [
    "CraftGRN",
    "TrainingConfig",
    "create_craftgrn_object",
    "download_tfbs_models",
    "evaluate_tfbs",
    "export_tfbs",
    "list_tfbs_models",
    "load_craftgrn_object",
    "predict_tfbs",
    "remove_tfbs_model",
    "summarize_object",
    "supported_tfs",
    "train_local_tfbs_model",
]


def _ask_once() -> None:
    from craftgrn.core.prompt import ask_download

    with contextlib.suppress(Exception):  # the question must never break the import
        ask_download()


_ask_once()
