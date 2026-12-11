# DS2 统一参考注释冻结报告

**日期**：2026-12-04
**证据来源**：用户人工执行 `DS2_prepare_reference.sh` 并回传输出；本智能体在 Windows 侧只读核验了生成文件与哈希。

## 1. 判决

**参考注释冻结完成，通过**。三个物种的参考 FASTA/GTF 与 CDS 集均已固定，SHA-256 已记录。此结果仅限参考资源；尚未进行 reads 比对或计数。

## 2. 固定版本与输入哈希

| 物种 | 参考版本 | 输入文件 | 实测 SHA-256 |
|---|---|---|---|
| Human | GRCh38.p14 / GCF_000001405.40 | genomic.gtf.gz | `158e532b9ee2632ee605aaac8081d85180d4933b0eff0b128a6e52dde8d6b11a` |
| Human | 同上 | genomic.fna.gz | `11912a45a545bf01a10b2a7f10eb7a42924436b4d19b476b1899834fb7ba74a3` |
| Yeast | S288C R64 / GCF_000146045.2 | genomic.gtf.gz | `b43af4bd39ae4d53afe6addb957b448ebdcfba48dd7c18066259b3322fbc8b8c` |
| Yeast | 同上 | genomic.fna.gz | `1ec41f951b35f2752d5065edeafe6972455609d4383fb36dae12519a60b27a73` |
| E. coli | K-12 MG1655 / GCF_000005845.2 (NC_000913.3) | genomic.gtf.gz | `968b93d2a2b5c5cc9e776dc26306cebff50cb7f754f023311ac27fd5bb4f4b84` |
| E. coli | 同上 | genomic.fna.gz | `a96d3cfa58c88d477013c768f90a11d2386d42a70d566abfb6d9013dcbd24255` |

FASTA 与 GTF 来自同一 NCBI RefSeq assembly accession，版本匹配。人类 FASTA 在 DS1 未记录预期哈希，本轮记录实测值。

## 3. CDS 构建结果

| 物种 | 含 CDS 转录本 | 基因 | 保留基因 | <150 codons 排除 | 内部终止排除 |
|---|---:|---:|---:|---:|---:|
| Human | 146,711 | 24,167 | 21,269 | 2,740 | 158 |
| Yeast | 6,027 | 6,027 | 5,166 | 840 | 21 |
| E. coli | 4,318 | 4,308 | 3,338 | 965 | 5 |

规则：每基因最长 CDS；同长度按 transcript ID 升序；排除 <150 codons 与内部终止密码子；负链反向互补并重排；尾端不完整密码子截断。

起始密码子：human 21,173/21,269 为 ATG；yeast 5,166/5,166 为 ATG；E. coli 2,998/3,338 为 ATG。非 ATG 起始已记录但未删除。

**终止密码子说明**：NCBI RefSeq GTF 的 CDS feature 通常不包含终止密码子，因此 QC 报告中所有保留 CDS 的“末端密码子非终止”是注释约定结果，不代表构建错误；后续 P-site 映射须按此约定处理 CDS 末端边界。

## 4. 输出文件与哈希

| 文件 | SHA-256 |
|---|---|
| `reference_human_cds.fasta` | `ca515ec573fbd66b97a35aaed3d9bfded190d98e19d0ceef150fc5a19a875f25` |
| `reference_human_gene_transcript_mapping.csv` | `55a4eaf5daeca4426d7001256a2a120146fc069e17885495a53c6165bb5ccb70` |
| `reference_human_qc.md` | `f611ac6e8f83d43c735a8beca9d3f52b2b81eee7f79ba851aecf898640c6ef92` |
| `reference_yeast_cds.fasta` | `cdabb20d58f4b783e3d64f12cec3def48b29b2d38232bf2309ffb6352a3b0fcd` |
| `reference_yeast_gene_transcript_mapping.csv` | `4042718c3169606de60d231942c82f4e57347024b68a7f5e26a9b1a5ec0a7ab8` |
| `reference_yeast_qc.md` | `b456417f42d46ae5ab9604da81df7bf16978f21e8330400046b8916d30765f30` |
| `reference_ecoli_cds.fasta` | `98a41640ea3aaca007a3545832e02140954e0b7e24fb5c559789dd538636cea2` |
| `reference_ecoli_gene_transcript_mapping.csv` | `b78fc001d225e70ebbf5028f58b5c0f66205cb64a3af24fde85e1461a0d4eb31` |
| `reference_ecoli_qc.md` | `a44325520735079c735ab9c0be708f1c52a4d3fbe930a87581517cbf81335118` |

完整清单：`DS2/reference/reference_output_sha256.tsv`（其自身 SHA-256 为 `65283c50e5936c4189cdcd0156e07c345d732c35f0fb899a7cbc8ae3691bcab7`）。

## 5. 限制

GSE326239 与 GSE319739 的原始构建版本与本项目固定版本不同，后续必须使用上述固定 CDS 重新比对，不得拼接作者原始坐标计数。
