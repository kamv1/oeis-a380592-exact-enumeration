# User manual / Kullanım kılavuzu

## English

### 1. Run in Google Colab

1. Open the notebook using the README's **Open in Colab** button.
2. Sign in to Google if Colab asks. Select a CPU runtime (GPU is unnecessary).
3. Choose **Runtime → Run all**. The first code cell writes the embedded C++ engine; the second compiles it. Subsequent cells check OEIS values, n=9 and n=10.
4. For a quicker run, set `RUN_N10 = False` in the n=10 cell. Keep it `True` for the complete calculation.
5. To compare a second independent n=10 result, set `candidate10 = <your integer>` before executing that cell.
6. The last cell writes `A380592_results.json`, `A380592_by_score.csv`, and `a380592.cpp`. In the file panel, download them.
7. Treat large counts as text or arbitrary-precision integers. Excel's automatic numeric parsing can round them.

No paid plan or API is required. Colab runtimes may disconnect; n=10 takes longer and actual runtime depends on the CPU.

### 2. Run locally

Prerequisites: Python 3.8+ and a compatible GCC/g++ C++17 compiler. On Windows, use WSL with Python and GCC or a compatible environment. Native MSVC does not support the exact compiler extension used here.

From the repository root:

```bash
python3 verify.py --max-n 4
python3 verify.py --max-n 9
python3 verify.py --max-n 10 --output verification.json
```

The verifier automatically compiles to a temporary directory, runs the requested cases, compares all totals to the reference data, checks common-score subtotals where available, and uses a separate brute-force Python reference for n<=4.

Other options:
- `--min-n 10 --max-n 10`: compute only n=10.
- `--compiler g++`: choose a compiler executable.
- `--skip-brute`: skip the direct small-case reference (not recommended for a full verification).
- `--output verification.json`: save exact decimal strings and runtime data.

A result is valid only if the process finishes successfully with “All requested checks passed.” The optional JSON includes the SHA-256 of the source.

### 3. Troubleshooting

- **g++ not found:** install a GCC compiler for your platform; the notebook uses the standard Colab C++ compiler.
- **Overflow:** the engine intentionally aborts rather than silently returning a rounded/wrapped result. Do not report a partial total.
- **Slow n=10:** try the n=9 or n=4 run first. Memory and CPU timing vary.
- **Unexpected result:** report n, all printed score counts, compiler/version, source revision and platform via a GitHub issue.
- **CSV rounding:** import columns as text; JSON stores counts as strings.

## Türkçe

### 1. Colab ile

1. README sayfasındaki **Open in Colab** düğmesine bas.
2. CPU çalışma zamanını seç; GPU gerekmez.
3. **Çalışma zamanı → Tümünü çalıştır** seçeneğiyle hücreleri çalıştır.
4. İlk sekiz terim OEIS ile kontrol edilir. Ardından n=9 ve n=10 sayımları yapılır.
5. n=10 hesabını atlamak için `RUN_N10 = False`; karşılaştırma yapmak için `candidate10` değişkenine tam sayı gir.
6. Son hücrede oluşturulan JSON ve CSV dosyalarını Colab dosya panelinden indir.

### 2. Kendi bilgisayarında

Python 3.8+ ve GCC/g++ C++17 gereklidir. Windows için WSL kullanılabilir. Repo klasöründe:

```bash
python3 verify.py --max-n 9
python3 verify.py --max-n 10 --output verification.json
```

Sadece n=10 için:

```bash
python3 verify.py --min-n 10 --max-n 10
```

Hesaplanan tam sayılar referanslarla karşılaştırılır; n=1..4 için bağımsız kaba kuvvet kontrolü de yapılır. Bütün kontrollerin başarılı olması gerekir.

Büyük tam sayıları Excel'e normal sayı olarak yapıştırmayın; metin olarak içe aktarın. Sonuç uyuşmazsa kaynak kodunun sürümünü, derleyici bilgisini ve çıktıları GitHub issue olarak paylaşın.
