<div align="center">

# sanger-cli

**Sanger dizileme (`.ab1`) ve FASTQ kalite kontrolü için çift modlu terminal arayüzü (`basic` / `complex`), canlı kromatogram + 96-kuyu plaka denetçisi, base re-calling, uçtan uca biyoinformatik iş akışları ve çoklu veritabanlı paralel BLAST Excel raporlama aracı.**

[![Sürüm: v3.0.0](https://img.shields.io/badge/s%C3%BCr%C3%BCm-v3.0.0-0ea5e9.svg)](#temel-%C3%B6zellikler)
[![Arayüz Modları: Basic | Complex](https://img.shields.io/badge/Aray%C3%BCz%20Modlar%C4%B1-Basic%20%7C%20Complex-8b5cf6.svg)](#h%C4%B1zl%C4%B1-ba%C5%9Flang%C4%B1%C3%A7--etkile%C5%9Fimli-mod)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/lisans-MIT-green.svg)](LICENSE)
[![Languages: EN / TR](https://img.shields.io/badge/diller-EN%20%7C%20TR-blue.svg)](README.md)
[![Tests: 215 passing](https://img.shields.io/badge/testler-215%20ge%C3%A7ti-brightgreen.svg)](#test-ve-geli%C5%9Ftirme)
[![Yapay Zeka / Vibe Coding ile Geliştirildi](https://img.shields.io/badge/Yapay%20Zeka-Vibe%20Coding-purple.svg)](#geli%C5%9Ftirme-ve-yapay-zeka-notu)

[English (README.md)](README.md) | **Türkçe**

</div>

---

## Temel Özellikler

- **Çift Modlu Terminal Arayüzü (`--ui basic` / `--ui complex`) ve Canlı QC Denetçisi**:
  - **Basic Mod**: Hızlı, sade tablo görünümü ve rehberli menü.
  - **Complex Mod (`--ui complex`)**: Canlı etkileşimli TUI paneli:
    - **Zero-Drift Blok Kromatogram**: 4 kanallı `DATA 9–12` pik izleri, baz çağrıları ve Phred kalite çubukları tek sütun hizasında (`←`/`→` ile kaydırma).
    - **Etkileşimli 96-Kuyu Plaka Haritası (`A01–H12`)**: Pass/fail renk kodlaması ve **`w` tuşu ile kuyu yeniden atama / takas** (`.sanger_plate_map.json` olarak kalıcı kaydedilir, `reset`/`sıfırla` destekli).
    - **Kısayollar**: `↑`/`↓` örnek seçimi, `←`/`→` kromatogram kaydırma, `d`/`v` Basic/Complex geçişi, `w` kuyu atama, `r` hızlı recall, `s` rapor kaydetme.
- **Sanger (`.ab1`) ve FASTQ Kalite Kontrolü (`qc`)**: Dizi uzunluğu, Mean QV, Median QV, Q20%, Q30%, CRL20 (Q≥20 kesintisiz okuma uzunluğu), Clean Peak % ve belirsiz (`N`) baz sayılarını hesaplar; özelleştirilebilir eşiklerle IYI/KOTU (PASS/FAIL) `.txt` raporları üretir.
- **Kromatogram Tabanlı Base Re-calling (`recall`)**: Düşük kaliteli kromatogramları kurtarmak için `DATA 9–12` izleri üzerinde faz takibi ve ikinci türev eğrilik skorlaması uygular; güncellenmiş `.ab1`, `.fasta`, `.fastq` ve özet dosyalarını `base_recall/` klasörüne yazar.
- **Toplu Format Dönüşümü (`convert`)**: Tekli dosyalar veya tüm klasör için `.ab1` → `.fasta` (isteğe bağlı `--min-q` kalite kırpma ile), `.ab1` → `.fastq` ve `.fasta`/`.fas`/`.fa`/`.fna` → `.fastq` (ayarlanabilir `--default-q` Phred skoru ile) dönüşümü yapar.
- **İleri / Geri Okuma Birleştirme (`assemble`)**: İleri (`_F`) ve geri (`_R`) Sanger okumalarını otomatik eşleştirir, ters-tümleyen çakışma hizalaması ve kalite ağırlıklı konsensüs çözümlemesi ile `.fasta`/`.fastq` çıktısı üretir.
- **Varyant Çağrısı ve Heterozigot Pik Tespiti (`variant`)**: `.ab1` kromatogramlarını referans FASTA'ya karşı hizalayarak SNP, indel ve heterozigot ikincil pikleri tespit eder; `.tsv`, `.vcf` veya stilli `.xlsx` olarak dışa aktarır.
- **İnteraktif HTML QC Raporu (`report`)**: SVG kalite dağılım grafikleri ve örnek bazlı metrikler içeren tek dosyalık interaktif HTML5 raporu oluşturur.
- **Çoklu Veritabanlı Paralel BLAST → Stilli Excel (`.xlsx`) Raporları (`blast`)**: **8 yerleşik sağlayıcı** (NCBI BLAST, BOLD Systems, EMBL-EBI ENA, DDBJ, UNITE, SILVA, GTDB, EzBioCloud) ve **kullanıcı tanımlı özel BLAST veritabanları** (yerel FASTA/BLAST DB veya uzak REST API) ile çalışır. `--workers` ile paralel sorgulama ve yerleşik **SQLite BLAST önbelleği** kullanır; `Özet` sayfası ve örnek başına Top-N eşleşme sayfaları içeren renkli Excel raporları oluşturur.
- **Rust Hızlandırmalı Çekirdek (`sanger-core` / PyO3)**: Otomatik saf Python fallback desteğine sahip derlenmiş Rust motoru (`abi3-py39`):
  - **96 kuyucuklu QC + FASTQ**: **40.8x** hızlanma
  - **96 dosya Base Recall**: **<1s** içinde tamamlanma
  - **Yerel FASTA Arama**: 2-bit k-mer ön filtreleme + Smith-Waterman lokal hizalama
- **Etkileşimli Klasör Gezgini ve Ayarlar**: Ana menüden çıkmadan klasörler arasında gezinin (`ls`/`dir`, `..`, `cd <yol>`, alt klasöre giriş `d1`/`d2`, `mkdir`, gizli dosyaları göster/gizle) ve dil, özel BLAST veritabanı ve BLAST e-posta ayarlarını yönetin.
- **Tam Çift Dilli Deneyim (`tr` / `en`)**: Hem CLI arayüzü hem de üretilen tüm çıktı dosyaları (`.txt` QC raporları ve `.xlsx` Excel sayfaları) Türkçe ve İngilizce olarak desteklenir.
- **Yeni Biyoinformatik İş Akışı Komutları**:
  - `trace`: Terminal içi kalite renkli baz ve kromatogram önizlemesi (`--start`, `--width`).
  - `pipeline`: Tek komutla uçtan uca hazır iş akışı (`--preset 16s|its|coi`, QC → recall → trim → assemble → report + `manifest.json`).
  - `screen`: Dye-blob, karışık şablon (`MIXED_TEMPLATE`), vektör ve özel primer taraması.
  - `deconvolve`: Heterozigot InDel (çift pik) çerçeve kayması dekonvolüsyonu.
  - `plate`: SampleSheet (`.csv`/`.tsv`/`.xlsx`) ile dosya yeniden adlandırma (`rename`, dry-run / `--apply`) ve başarısız örnekler için re-sequence listesi (`reseq`).
  - `export`: Otomatik yönlü multi-FASTA + `metadata.tsv`, BankIt/BOLD yükleme şablonu ve opsiyonel `mafft`/`muscle` MSA.
  - `doctor` & `completion`: Sistem/Rust/önbellek tanılama (`--json`) ve kabuk tab tamamlama (`bash`/`zsh`/`fish`).

---

## Kurulum

### Linux / macOS (`pip` ile)

```bash
git clone https://github.com/Bertan-Y/Sanger-cli.git
cd Sanger-cli
python3 -m venv .venv
source .venv/bin/activate
pip install --upgrade pip
pip install -e .
```

Kurulumu doğrulayın:

```bash
sanger-cli --version
sanger-cli --help
```

> Kurulum hem `sanger-cli` hem de `sangercli` komutlarını kullanılabilir hale getirir.

### macOS Tek Komutla Kurulum (`install_mac.sh`)

macOS (Apple Silicon M1/M2/M3/M4 ve Intel) ortamında `install_mac.sh`, Homebrew/Python PEP 668 (`externally-managed-environment`) hatasına takılmadan `$HOME/.local/share/sanger-cli-venv` altında izole bir sanal ortam oluşturur ve `sanger-cli` ile `sangercli` komutlarını `$HOME/.local/bin` dizinine bağlar:

```bash
chmod +x install_mac.sh
./install_mac.sh
source ~/.zshrc
```

### Windows

#### Çift Tıkla / PowerShell Kurulumu (`install_windows.bat` / `install_windows.ps1`)

1. [python.org/downloads/windows](https://www.python.org/downloads/windows/) adresinden Python 3.9+ kurulu olduğundan emin olun (kurulum sırasında **"Add Python to PATH"** seçeneğini işaretleyin).
2. Depo kök dizinindeki **`install_windows.bat`** dosyasına çift tıklayın veya PowerShell üzerinden doğrudan çalıştırın:

```powershell
git clone https://github.com/Bertan-Y/Sanger-cli.git
cd Sanger-cli
powershell -NoProfile -ExecutionPolicy Bypass -File .\install_windows.ps1
```

Kurucu, `%LOCALAPPDATA%\sanger-cli-venv` altında izole bir sanal ortam oluşturur, `%LOCALAPPDATA%\sanger-cli\bin` dizinine `sanger-cli.cmd` ve `sangercli.cmd` başlatıcılarını yazar ve bu dizini Kullanıcı `PATH` değişkenine ekler. İşlem sonrası PowerShell/CMD penceresini yeniden açıp `sanger-cli --help` komutunu çalıştırabilirsiniz.

#### Windows (Sanal Ortamda `pip install -e .`)

```powershell
git clone https://github.com/Bertan-Y/Sanger-cli.git
cd Sanger-cli
py -3 -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
pip install -e .
```

> **Not:** PowerShell, ExecutionPolicy nedeniyle `Activate.ps1` betiğini engellerse önce `Set-ExecutionPolicy -Scope CurrentUser RemoteSigned` komutunu çalıştırabilirsiniz (veya Komut İstemi / CMD içinde `.venv\Scripts\activate.bat` kullanabilirsiniz). Kurulumdan sonra `sanger-cli --version` komutuyla doğrulayın.

### Güncelleme / Yükseltme

Mevcut `sanger-cli` v2.0+ kurulumunu yerinde güncellemek için:

```bash
sanger-cli update
```

Eski sürümlerden (ör. `v1.0.0`) çakışmasız yükseltme yapmak için tek-satır komut:

```bash
pip install --upgrade https://github.com/Bertan-Y/Sanger-cli/archive/refs/heads/main.zip
```

---

## Docker (GitHub Packages)

Docker ile Linux ve macOS'ta (Apple Silicon dahil) çalışır:

```bash
docker pull ghcr.io/bertan-y/sanger-cli:3.0.0
docker run --rm -v "$PWD":/data ghcr.io/bertan-y/sanger-cli:3.0.0 --help
```

## Hızlı Başlangıç — Etkileşimli Mod

Alt komut vermeden çalıştırdığınızda (veya bir çalışma klasörü yolu verdiğinizde) rehberli etkileşimli menü açılır; arayüz modunu `--ui` bayrağıyla doğrudan seçebilirsiniz:

```bash
# Varsayılan rehberli menü (Basic mod)
sanger-cli
sanger-cli --ui basic

# Doğrudan Complex TUI modunda başlat (canlı kromatogram + 96-kuyu plaka denetçisi)
sanger-cli --ui complex /veri/ornekler
```

```text
  1  Kalite Kontrol (QC)   — .ab1 / .fastq (klasör, çoklu, tek dosya)
  H  Hızlı QC              — Tek tuşla tüm klasörü analiz et
  2  Base Recall           — Çoklu seçim + etkileşimli parametre (base_recall/)
  3  Format Dönüştür       — .ab1 -> fasta/ | fastq/, .fasta -> fastq/
  4  BLAST                 — Top 10 tür + okuma kalitesi (.xlsx)
  5  QC ve Klasör Ayarları — QC eşikleri ve çalışma klasörü
  6  Ayarlar               — Dil ve özel BLAST veritabanları
  7  Klasör Gezgini (İçerik Listele / Klasör Değiştir)
  8  F+R Konsensüs Birleştir — İleri/geri okumaları birleştir (assemble)
  9  Varyant Çağırma       — Referans FASTA ile SNP/InDel analizi (variant)
 10  HTML/SVG Rapor        — 96-well plaka + kromatogram raporu (report)
  ?  Yardım                — Komut satırı ve kullanım özeti
  0  Çıkış
  Kısayollar: ls/dir (listele) | .. (üst klasör) | cd <yol> (klasör değiştir)
```

---

## CLI Alt Komutları ve Örnekler

Tüm alt komutlarda `--lang {tr,en}` bayrağı ile arayüz ve çıktı dili tek seferlik olarak belirlenebilir.

### 1. Kalite Kontrol (`qc`)

```bash
# Bir klasördeki tüm .ab1 ve .fastq/.fq dosyalarını varsayılan eşiklerle analiz et
sanger-cli --lang tr qc -d ./ornekler

# Özel kalite eşikleri (Min Uzunluk, Mean QV, Q20%, CRL20)
sanger-cli qc -d ./ornekler --min-len 300 --min-qv 25 --min-q20 60 --min-crl 200

# Belirli dosyaları .txt raporu yazmadan yalnızca ekranda incele
sanger-cli qc ornek1.ab1 ornek2.fastq --no-txt
```

### 2. Base Re-calling (`recall`)

```bash
# Son çağrılan bazdan sonraki düşük kaliteli bölgeyi kurtar (varsayılan mod)
sanger-cli recall ornek_E12.ab1

# Tüm iz üzerinde eğrilik ağırlığı ve özel çıktı klasörü ile yeniden çağırma
sanger-cli recall ornek_E12.ab1 ornek_B12.ab1 \
  --mode full_trace --curv-weight 2.0 --spacing 11.5 --min-amp 25 -o ./cikti_recall

# İz yumuşatma ve taban çizgisi çıkarma ile karışık pik (heterozigot IUPAC) tespiti
sanger-cli recall ornek_E12.ab1 --mixed-peak-ratio 0.35 --smooth --baseline-subtract
```

### 3. Format Dönüşümü (`convert`)

```bash
# .ab1 -> .fasta (Q>=20 kırpma ile)
sanger-cli convert ab12fasta -d ./ornekler --min-q 20

# .ab1 -> .fasta (Mott kalite kırpması ve otomatik primer/adaptör kırpması ile)
sanger-cli convert ab12fasta -d ./ornekler --trim-method mott --trim-primers

# Belirli .ab1 dosyalarını .fastq formatına dönüştür
sanger-cli convert ab12fastq ornek1.ab1 ornek2.ab1

# .fasta/.fas/.fa/.fna -> .fastq (sabit Phred skoru, varsayılan: 40)
sanger-cli convert fasta2fastq -d ./ornekler --default-q 35
```

### 4. Çoklu Veritabanlı Paralel BLAST (`blast`)

```bash
# NCBI BLAST (Fungal ITS RefSeq) — 4 paralel işçi ile
sanger-cli --lang tr blast -d ./ornekler \
  --provider ncbi --db its_refseq_fungi --workers 4 --hits 10 -o its_sonuclari.xlsx

# BOLD Systems DNA Barkodlama (Hayvan COI)
sanger-cli blast -d ./ornekler --provider bold --db COX1 -o bold_coi.xlsx

# Yerel UNITE ITS FASTA veya BLAST DB ile sorgulama
sanger-cli blast -d ./ornekler --provider unite --db-path /veri/unite_its.fasta -o unite.xlsx

# EzBioCloud 16S rRNA (API anahtarı veya yerel FASTA ile)
sanger-cli blast -d ./ornekler --provider ezbiocloud --api-key "$EZBIOCLOUD_API_KEY" -o ezbio.xlsx
```

### 5. F+R Konsensüs Birleştirme (`assemble`)

```bash
# Bir klasördeki tüm İleri (F) ve Geri (R) okumaları otomatik eşleştir ve birleştir
sanger-cli assemble -d ./samples --min-overlap 20 --min-identity 0.75

# Belirli bir F+R çiftini birleştir ve konsensüs çıktılarını özel klasöre yaz
sanger-cli assemble sample_27F.ab1 sample_1492R.ab1 -o ./consensus
```

### 6. Referans Diziye Hizalama & SNP/Indel Çağırma (`variant`)

```bash
# Bir okumayı referans FASTA'ya hizala ve tüm rapor formatlarını (VCF, TSV, JSON) üret
sanger-cli variant sample.ab1 -r reference.fasta --format all

# Klasördeki tüm örneklerde toplu varyant çağırma ve VCF çıktısı
sanger-cli variant -d ./samples -r ref.fasta --format vcf -o ./variants
```

### 7. Etkileşimli Çevrimdışı HTML/SVG Raporu (`report`)

```bash
# Etkileşimli, çevrimdışı 96-kuyucuklu plaka + kromatogram HTML/SVG raporu oluştur
sanger-cli report -d ./samples -o sanger_report.html --max-traces 96
```

### 8. Terminal İçi Kromatogram Önizleme (`trace`)

```bash
# Kalite renkli bazları ve DATA 9-12 kromatogram piklerini terminalde görüntüle
sanger-cli trace ornek_A01.ab1 --start 120 --width 30
```

### 9. Uçtan Uca Hazır İş Akışı (`pipeline`)

```bash
# Tek komutla 16S iş akışı (QC -> recall -> trim -> assemble -> report + manifest.json)
sanger-cli pipeline -d ./ornekler --preset 16s -o ./sonuclar

# Yerel BLAST veritabanı ve JSON özeti ile mantar ITS iş akışı
sanger-cli pipeline -d ./ornekler --preset its --with-blast --db-path /veri/unite_its.fasta --json
```

### 10. Dye-Blob, Karışık Şablon, Vektör ve Primer Taraması (`screen`)

```bash
# Klasörü dye-blob, MIXED_TEMPLATE ve vektör/özel primer kalıntılarına karşı tara
sanger-cli screen -d ./ornekler --primers ozel_primerler.fasta --vectors vektorler.fasta
```

### 11. Heterozigot InDel Dekonvolüsyonu (`deconvolve`)

```bash
# Heterozigot çerçeve kayması InDel'lerinden kaynaklanan çift pikleri iki alele ayır
sanger-cli deconvolve ornek_het.ab1 -r referans.fasta --ratio 0.30
```

### 12. Plaka SampleSheet Yeniden Adlandırma & Re-sequence Listesi (`plate`)

```bash
# SampleSheet (.csv/.tsv/.xlsx) ile yeniden adlandırmayı önizle (dry-run)
sanger-cli plate rename -d ./ornekler --sheet plaka_listesi.csv

# Yeniden adlandırmayı uygula ve başarısız örnekler için re-sequence listesi üret
sanger-cli plate rename -d ./ornekler --sheet plaka_listesi.csv --apply
sanger-cli plate reseq -d ./ornekler -o resequence_list.xlsx
```

### 13. Multi-FASTA, BankIt/BOLD ve MSA Dışa Aktarımı (`export`)

```bash
# Geçen okumaları otomatik yönlendir, multi-FASTA + metadata.tsv + BankIt şablonu ve MSA üret
sanger-cli export -d ./ornekler -o ./export_bundle -r referans.fasta --template bankit --msa
```

### 14. Sistem Tanılama & Kabuk Tamamlama (`doctor` / `completion`)

```bash
# Python, Rust çekirdeği (sanger-core), dış araçlar (blastn/mafft) ve önbellek sağlığını kontrol et
sanger-cli doctor --json

# Kabuk tab tamamlama betiği üret (bash, zsh veya fish)
sanger-cli completion zsh > ~/.zsh/completions/_sanger-cli
```

### 15. Tek Komutla Çakışmasız Güncelleme (`update`)

```bash
# GitHub üzerinde daha yeni bir sürüm olup olmadığını kontrol et
sanger-cli update --check

# sanger-cli'ı bağımlılık çakışması olmadan en son sürüme güncelle
sanger-cli update

# Yalnızca saf Python güncellemesi yap (Rust/maturin derlemesini atla)
sanger-cli update --pure-python
```

---

## Desteklenen BLAST Veritabanları

| Sağlayıcı ID | Sağlayıcı Adı | Biyolojik Kapsam | Mod / Notlar |
| :--- | :--- | :--- | :--- |
| `ncbi` | **NCBI BLAST** | Genel Nükleotid, ITS, 16S rRNA | Uzak (`nt`, `core_nt`, `its_refseq_fungi`, `16S_ribosomal_rna`; `--entrez` destekli) |
| `bold` | **BOLD Systems** | Hayvan COI, Bitki `rbcL`/`matK`, Mantar ITS | Uzak (`COX1`, `COX1_SPECIES`, `COX1_SPECIES_PUBLIC`, `ITS`, `RBCL`, `MATK`) |
| `ebi` | **EMBL-EBI (ENA) BLAST** | Genel Nükleotid – INSDC | Uzak (`em_all`, `em_pro`, `em_fun`, `em_pln`, `em_ncr_std`) |
| `ddbj` | **DDBJ BLAST** | Genel Nükleotid – INSDC Asya Yansısı | Uzak (`ddbjall`, `16S`) |
| `unite` | **UNITE** | Mantarlar – ITS | Yerel (`--db-path` FASTA veya `blastn` DB; `blastn` varsa kullanır, yoksa Python eşleştirici) |
| `silva` | **SILVA** | Bakteri / Arke / Ökaryot – 16S/18S/28S rRNA | Yerel (`--db-path` FASTA veya `blastn` DB) |
| `gtdb` | **GTDB** | Bakteri ve Arke – SSU rRNA | Yerel (`--db-path` FASTA veya `blastn` DB) |
| `ezbiocloud` | **EzBioCloud** | Bakteri ve Arke – 16S rRNA | Uzak REST API (`--api-key` / `EZBIOCLOUD_API_KEY`) veya Yerel FASTA (`--db-path`) |
| *Özel* | **Kullanıcı Tanımlı DB** | Herhangi bir özel referans seti | `Ayarlar → Yeni BLAST Veritabanı Ekle` menüsünden eklenir (yerel FASTA/BLAST DB veya uzak REST URL) |

---

## Yapılandırma ve Ortam Değişkenleri

Kalıcı kullanıcı ayarları (dil seçimi, özel BLAST veritabanları, kayıtlı yerel DB yolları, API anahtarları ve BLAST iletişim e-posta adresi) aşağıdaki dosyada saklanır:

```text
# Linux / macOS:
~/.config/sanger-cli/config.json

# Windows:
%APPDATA%\sanger-cli\config.json
```

*(Tanımlıysa `SANGER_CLI_CONFIG_DIR` veya `XDG_CONFIG_HOME` dizinine uyar; `APPDATA` tanımlı değilse `%USERPROFILE%\.config\sanger-cli\config.json` kullanılır.)*

| Ortam Değişkeni | Açıklama |
| :--- | :--- |
| `SANGER_CLI_LANG` | Arayüz ve çıktı dilini belirler (`tr` veya `en`). |
| `SANGER_CLI_EMAIL` | Uzak BLAST servislerine (EMBL-EBI / NCBI vb.) gönderilen iletişim e-posta adresi. |
| `EZBIOCLOUD_API_KEY` | EzBioCloud 16S rRNA tanımlama sorguları için API anahtarı. |
| `SANGER_CLI_CONFIG_DIR` | `config.json` dosyası için özel dizin (CI veya izole çalıştırmalar için). |
| `SANGER_CLI_DB_<PROVIDER>` | İlgili sağlayıcı için yerel FASTA veya BLAST DB yolu (ör: `SANGER_CLI_DB_UNITE`, `SANGER_CLI_DB_SILVA`). |

---

## AI / LLM & MCP ile Kullanım

`sanger-cli`, yapılandırılmış **Envelope v1 JSON** çıktısı, kendi kendini tanıtma (`describe`), `--dry-run` önizleme ve hazır ajan şablonları (`llms.txt`, `AGENTS.md`, `SKILL.md`, Cursor kuralları) ile yapay zekâ ajanları ve MCP istemcileri tarafından güvenli ve etkileşimsiz biçimde kullanılmak üzere tasarlanmıştır.

### Temel Ajan Komutları

```bash
# 1. Salt-okunur klasör/dosya keşfi (F+R çiftleri, hızlı QC özeti, önerilen adımlar)
sanger-cli inspect ./ornekler --json --no-input

# 2. Alt komutları, bayrakları, preset'leri ve sağlayıcıları JSON şeması olarak keşfet
sanger-cli describe --json --no-input
sanger-cli describe blast --json --no-input

# 3. Uzun ağ çağrılarını veya dosya yazan adımları çalıştırmadan önce önizle
sanger-cli blast -d ./ornekler --db its_refseq_fungi --dry-run --json --no-input
sanger-cli convert ab12fasta -d ./ornekler --dry-run --json --no-input

# 4. Etkileşimsiz modda Envelope v1 JSON çıktısıyla çalıştır
sanger-cli qc -d ./ornekler --json --no-input
```

### MCP Sunucusu

İsteğe bağlı MCP bağımlılığını kurup istemci yapılandırma örneğini alın:

```bash
pip install "sanger-cli[mcp]"
sanger-cli mcp --list-tools --json
sanger-cli mcp --config-snippet --json
```

### Ajan Onboarding (`init-agent`)

Kullandığınız AI aracı için hazır yönerge dosyalarını ve anti-hallucination kurallarını üretin (`--force` verilmedikçe mevcut dosyalar korunur):

```bash
sanger-cli init-agent --target cursor --out-dir . --json
sanger-cli init-agent --target claude --out-dir . --json
sanger-cli init-agent --target antigravity --out-dir . --json
sanger-cli init-agent --target generic --out-dir . --json
```

Kısa LLM karar ağacı ve anti-hallucination kuralları için depo kökündeki [llms.txt](llms.txt) dosyasına göz atabilirsiniz.

---

## Test ve Geliştirme

Paketi geliştirme modunda kurup test paketini `pytest` ile çalıştırabilirsiniz:

```bash
pip install -e .
pip install pytest
python3 -m pytest -v
```

Katkılarınız memnuniyetle karşılanır! Pull request açmadan önce [CONTRIBUTING.md](CONTRIBUTING.md) rehberine göz atabilirsiniz.

---

## Geliştirme ve Yapay Zeka Notu

`sanger-cli` projesinin fikri, mimarisi, alan gereksinimleri ve tüm yönlendirmesi, yazar tarafından **yapay zeka destekli geliştirme (*vibe coding*)** yaklaşımıyla oluşturulmuş ve doğrulanmıştır. Her biyoinformatik iş akışı, terminal arayüzü etkileşimi ve sınır durumları yapay zeka kodlama asistanlarıyla yinelemeli olarak tasarlanmış, test edilmiş ve onaylanmıştır.

---

## Lisans

[MIT Lisansı](LICENSE) ile yayımlanmıştır.
