# sanger-cli

Sanger dizileme (`.ab1`) dosyaları için kalite kontrol (QC), otomatik base recall, format dönüşümü (`.ab1` -> FASTA / FASTQ) ve NCBI BLAST Excel raporlama aracı.

macOS (Apple Silicon M1/M2/M3/M4 ve Intel) ile Linux ortamlarında sorunsuz çalışacak şekilde paketlenmiştir.

---

## macOS Kurulumu (Önerilen - Tek Komut)

1. `sanger-cli-macos.zip` dosyasını çift tıklayarak açın (veya Terminalde `unzip sanger-cli-macos.zip` çalıştırın).
2. **Terminal** uygulamasını açın ve klasöre girin:
   ```bash
   cd ~/Downloads/sanger-cli
   ```
   *(Arşivi Masaüstü'nde açtıysanız `cd ~/Desktop/sanger-cli` yazın.)*
3. Kurulum betiğini çalıştırın:
   ```bash
   chmod +x install_mac.sh
   ./install_mac.sh
   ```
4. Eğer kurulum sonunda PATH güncellendiyse, mevcut terminal penceresinde hemen etkinleştirmek için:
   ```bash
   source ~/.zshrc
   ```

> **Not:** `install_mac.sh`, macOS'taki Homebrew/Python PEP 668 (`externally-managed-environment`) hatasına takılmadan `$HOME/.local/share/sanger-cli-venv` altında izole bir sanal ortam oluşturur ve `sanger-cli` ile `sangercli` komutlarını `$HOME/.local/bin` dizinine bağlar.

### Python 3 Kurulu Değilse (macOS)
- Homebrew ile: `brew install python`
- Veya resmi kurucu ile: https://www.python.org/downloads/macos/

---

## Manuel Kurulum (Alternatif)

Sanal ortamı kendiniz oluşturmak isterseniz:

```bash
cd sanger-cli
python3 -m venv .venv
source .venv/bin/activate
pip install --upgrade pip
pip install .
```

Kurulumu doğrulamak için:
```bash
sanger-cli --help
```

---

## Hızlı Kullanım Rehberi

### Etkileşimli Mod (Menü)
Hiçbir argüman vermeden çalıştırdığınızda adım adım rehberli etkileşimli menü açılır:
```bash
sanger-cli
```

### Alt Komutlar (CLI)
| Komut | Açıklama |
| --- | --- |
| `sanger-cli --help` | Genel yardım ve tüm alt komutları listeler |
| `sanger-cli qc --help` | Kalite kontrol (Q20/Q30, trim, raporlama) parametreleri |
| `sanger-cli recall --help` | `.ab1` kromatogramlarından yeniden baz çağırma (recall) parametreleri |
| `sanger-cli convert --help` | `.ab1` / FASTA / FASTQ toplu format dönüşüm seçenekleri |
| `sanger-cli blast --help` | NCBI BLAST sorgulama ve Excel (`.xlsx`) çıktı seçenekleri |

### Kısa Örnekler
```bash
# Bir klasördeki tüm .ab1 ve .fastq dosyalarına kalite kontrol uygula
sanger-cli qc -d ./ornekler --min-qv 25

# Düşük kaliteli bazları yeniden çağır (recall)
sanger-cli recall bozuk.ab1 --mode full_trace

# .ab1 dosyalarını FASTA formatına dönüştür
sanger-cli convert ab12fasta -d ./ornekler --min-q 20

# Dizileri NCBI BLAST ile sorgula ve Excel raporu üret
sanger-cli blast -d ./ornekler --db its_refseq_fungi --hits 10 -o sonuc.xlsx
```
