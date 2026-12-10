"""Read and write library tables: Parquet for code, a CSV copy for people."""
import pandas as pd

from .config import TABLES


def write(df: pd.DataFrame, name: str, csv: bool = True) -> None:
    TABLES.mkdir(parents=True, exist_ok=True)
    df.to_parquet(TABLES / f"{name}.parquet", index=False)
    if csv:
        df.to_csv(TABLES / f"{name}.csv", index=False, date_format="%Y-%m-%d")


def read(name: str) -> pd.DataFrame:
    path = TABLES / f"{name}.parquet"
    if not path.exists():
        raise FileNotFoundError(f"{path} missing: run the step that builds '{name}' first")
    return pd.read_parquet(path)


def exists(name: str) -> bool:
    return (TABLES / f"{name}.parquet").exists()
