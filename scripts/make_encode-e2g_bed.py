#!/usr/bin/env python3
# parquetファイルを以下からダウンロードしてカレントディレクトリに置く
# - https://platform.opentargets.org/downloads/enhancer_to_gene/access
import pandas as pd
import glob


# 1: encode-e2gの全parquetを結合する（メモリ節約で必要な列に最初から絞っている
files = glob.glob("*.parquet")

dfs = []
for f in files:
    df = pd.read_parquet( f, columns=[ "chromosome", "start", "end", "geneId", "biosampleName", "score" ] )
    dfs.append(df)

df_all = pd.concat(dfs, ignore_index=True)


# 2~
# メモリ節約で染色体毎に解析する
chroms = df_all["chromosome"].unique()

for chrom in chroms:
    df_chr = df_all[df_all["chromosome"] == chrom]

    gene_ids = df_chr["geneId"].unique()
    chr_results = []

    # 遺伝子毎にまわす
    for gid in gene_ids:
        df_g = df_chr[df_chr["geneId"] == gid]

        rows = []
        # 各インターバルをposに分解して全インターバル分結合する
        for start, end, score in zip(
            df_g["start"],
            df_g["end"],
            df_g["score"],
        ):
            rows.append(
                pd.DataFrame({
                    "chromosome": chrom,
                    "pos": range(start, end + 1),
                    "geneId": gid,
                    "score": score,
                })
            )

        df_pos = pd.concat(rows, ignore_index=True)

        # pos x geneで最大スコアを出す
        df_max = (
            df_pos
            .groupby(["chromosome", "pos", "geneId"], as_index=False)["score"]
            .max()
        )

        chr_results.append(df_max)

    # 全遺伝子分結合する
    df = pd.concat(chr_results, ignore_index=True)
    out = f"{chrom}.gene_pos_max_score.tsv.gz"
    df.to_csv(out, sep="\t", index=False)

    # pos ごとにe2g列を作る
    df = pd.read_table(f'{chrom}.gene_pos_max_score.tsv.gz')
    df["e2g"] = df["geneId"] + "," + df["score"].round(2).astype(str)

    e2g_df = (
        df
        .groupby(["chromosome", "pos"], as_index=False)
        .agg({
            "e2g": lambda x: ";".join(sorted(x))
        })
    )

    # ソートして連続 pos & e2g が同じものをグループ化（pos が連続していない、または e2g が変わったら新しいグループ
    e2g_df = e2g_df.sort_values(["chromosome", "pos"]).reset_index(drop=True)

    e2g_df["group"] = (
        (e2g_df["e2g"] != e2g_df["e2g"].shift()) |
        (e2g_df["chromosome"] != e2g_df["chromosome"].shift()) |
        (e2g_df["pos"] != e2g_df["pos"].shift() + 1)
    ).cumsum()

    # interval 化
    bed_df = (
        e2g_df
        .groupby(["chromosome", "group", "e2g"], as_index=False)
        .agg(
            start=("pos", "min"),
            end=("pos", "max")
        )
    )

    # BED として保存
    bed_df["start"] = bed_df["start"] - 1
    bed_df["end"] = bed_df["end"]
    bed_df = bed_df[["chromosome", "start", "end", "e2g"]]
    bed_df.to_csv(f"{chrom}.encode_e2g.bed", sep="\t", header=False, index=False)

    # 明示的に解放
    del df
    del chr_results
