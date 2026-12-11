# DS2 环境部署报告

**日期**：2026-12-04
**证据来源**：用户人工在 WSL Ubuntu-22.04 内执行脚本并回传输出；本智能体未执行 `wsl.exe`。

## 1. 判决

**环境部署 GO**。Python 工具链与 R/Bioconductor 环境均创建成功并通过版本验证；WSL 内 ENA/NCBI HTTPS 下载通道已实测可用。

该判决仅针对环境，不代表 DS2 数据构建完成。

## 2. 已验证工具版本

| 工具 | 实测版本 |
|---|---|
| Python | 3.11.18 |
| sra-tools (fasterq-dump) | 3.4.1 |
| fastp | 1.4.0 |
| STAR | 2.7.10b |
| bowtie2 | 2.5.5 |
| samtools | 1.25 |
| ViennaRNA (RNAfold) | 2.8.0 |
| pysam | 0.24.1 |
| Biopython | 1.88 |
| pandas | 3.1.2 |
| numpy | 2.4.6 |
| scipy | 1.17.1 |
| statsmodels | 0.15.0 |
| R | 4.5.3 (2026-03-11) |

ORFik 通过 `bioconductor-orfik` 1.30.2 安装（RiboWaltz 在镜像中不存在，已替换并留档）。

## 3. 环境路径

- micromamba：`/root/micromamba/bin/micromamba`
- Python 环境：`/root/.local/share/mamba/envs/ds_code64`
- R 环境：`/root/.local/share/mamba/envs/ds_code64_r`
- 配置：`/root/.condarc`、`/root/.mambarc`（TUNA conda-forge / bioconda）

## 4. 资源

- WSL2 发行版：`Ubuntu-22.04`（Running）
- 内核：`6.18.58.1-microsoft-standard-WSL2`
- CPU：16 核；内存：62 GiB（可用约 61 GiB）
- WSL 根文件系统：`/dev/sde` 1007 GB，虚拟可用约 954 GB；宿主 C: 实际可用约 655 GB

## 5. 历史阻塞与解决

| 阻塞 | 状态 |
|---|---|
| Windows `schannel` 吊销检查 | 已通过 WSL 内原生 HTTPS 绕过 |
| `bzip2` 缺失导致 micromamba 解包失败 | 已改用 Python `tarfile` 解压 |
| `bioconductor-ribowaltz` 不存在 | 已改用 `bioconductor-orfik` 1.30.2 + R 4.5 |
| 验证脚本假 PASS | 已加入退出码判定 |
| ENA/NCBI 通道未验证 | 已实测：ENA FASTQ 200、NCBI 200 |

## 6. 限制

安装与执行均在 WSL 的 `root` 身份下完成，环境位于 `/root`。后续命令必须继续在 `Ubuntu-22.04` 的同一 root 会话中执行，否则环境不可见。未修改 Windows 系统配置或 `.wslconfig`。
