#!/usr/bin/env bash
set -euo pipefail

# sanger-cli kurulum betigi (macOS Apple Silicon / Intel & Linux)
# PEP 668 (externally-managed-environment) uyumlu izole venv kurulumu yapar.
# Pre-built .whl -> Cargo/Rust derlemesi -> Saf Python fallback sirasini izler.

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
VENV_DIR="$HOME/.local/share/sanger-cli-venv"
BIN_DIR="$HOME/.local/bin"

echo "=========================================="
echo "  sanger-cli Kurulum Betigi (macOS/Linux) "
echo "=========================================="
echo ""

# 1. Python 3 kontrolu
PYTHON_BIN=""
for candidate in python3 /opt/homebrew/bin/python3 /usr/local/bin/python3; do
    if command -v "$candidate" >/dev/null 2>&1; then
        PYTHON_BIN="$(command -v "$candidate")"
        break
    fi
done

if [ -z "$PYTHON_BIN" ]; then
    echo "HATA: Sisteminizde Python 3 bulunamadi."
    echo ""
    if [ "$(uname -s)" = "Darwin" ]; then
        echo "macOS icin Python 3 kurmak uzere asagidaki yontemlerden birini kullanabilirsiniz:"
        echo "  1) Homebrew ile:   brew install python"
        echo "  2) Resmi kurucu:   https://www.python.org/downloads/macos/"
    else
        echo "Lutfen sistem paket yoneticinizle Python 3.9+ ve venv modulunu kurun."
    fi
    exit 1
fi

PY_VERSION="$("$PYTHON_BIN" -c 'import sys; print(f"{sys.version_info.major}.{sys.version_info.minor}.{sys.version_info.micro}")')"
PY_OK="$("$PYTHON_BIN" -c 'import sys; print(1 if sys.version_info >= (3, 9) else 0)')"

if [ "$PY_OK" != "1" ]; then
    echo "HATA: Python 3.9 veya uzeri gereklidir. Bulunan surum: $PY_VERSION ($PYTHON_BIN)"
    if [ "$(uname -s)" = "Darwin" ]; then
        echo "Guncel Python kurulumu icin: brew install python veya https://www.python.org/downloads/macos/"
    fi
    exit 1
fi

echo "[1/4] Python bulundu: $PYTHON_BIN (v$PY_VERSION)"

# 2. Izole sanal ortam (venv) olusturma
echo "[2/4] Sanal ortam hazirlaniyor: $VENV_DIR"
mkdir -p "$(dirname "$VENV_DIR")"
if [ ! -d "$VENV_DIR" ] || [ ! -x "$VENV_DIR/bin/python" ]; then
    "$PYTHON_BIN" -m venv "$VENV_DIR"
fi

# 3. Paketi ve bagimliliklari kurma
echo "[3/4] sanger-cli ve bagimliliklari kuruluyor..."
"$VENV_DIR/bin/python" -m pip install --upgrade pip

INSTALLED_MODE=""

# 3a. Oncelik: wheels/ veya dist/ icinde pre-built .whl varsa kur
for wheel_dir in "$SCRIPT_DIR/wheels" "$SCRIPT_DIR/dist"; do
    if [ -d "$wheel_dir" ] && compgen -G "$wheel_dir"/*.whl >/dev/null 2>&1; then
        echo "  -> On-derlenmis wheel bulundu ($wheel_dir), kuruluyor..."
        if "$VENV_DIR/bin/python" -m pip install --upgrade --find-links "$wheel_dir" sanger-cli; then
            INSTALLED_MODE="wheel"
            break
        else
            echo "  -> Uyari: Wheel kurulumu basarisiz, diger yontemlere geciliyor..."
        fi
    fi
done

# 3b. Cargo/Rust kuruluysa maturin ile Rust uzantili kurulum yap
if [ -z "$INSTALLED_MODE" ] && command -v cargo >/dev/null 2>&1; then
    echo "  -> Cargo/Rust bulundu ($(cargo --version)), Rust hizlandirmali kurulum yapiliyor..."
    "$VENV_DIR/bin/python" -m pip install --upgrade "$SCRIPT_DIR"
    INSTALLED_MODE="rust-source"
fi

# 3c. Rust/Cargo yoksa ve wheel bulunamadiysa temiz saf Python fallback kurulumu
if [ -z "$INSTALLED_MODE" ]; then
    echo "  -> Cargo/Rust veya uyumlu .whl bulunamadi; saf Python (fallback) kurulumu yapiliyor..."
    "$VENV_DIR/bin/python" -m pip install --upgrade "openpyxl>=3.1" "requests>=2.28"

    SITE_PACKAGES="$("$VENV_DIR/bin/python" -c 'import sysconfig; print(sysconfig.get_path("purelib"))')"
    rm -rf "$SITE_PACKAGES/sanger_cli"
    cp -R "$SCRIPT_DIR/sanger_cli" "$SITE_PACKAGES/sanger_cli"

    for cmd_name in sanger-cli sangercli; do
        cat > "$VENV_DIR/bin/$cmd_name" <<EOF
#!$VENV_DIR/bin/python
import sys
from sanger_cli.cli import main

if __name__ == "__main__":
    sys.exit(main())
EOF
        chmod +x "$VENV_DIR/bin/$cmd_name"
    done
    INSTALLED_MODE="python-fallback"
fi

echo "  -> Kurulum modu: $INSTALLED_MODE"

# 4. ~/.local/bin altina sembolik baglantilar olusturma
echo "[4/4] Komut kisayollari olusturuluyor: $BIN_DIR"
mkdir -p "$BIN_DIR"
ln -sf "$VENV_DIR/bin/sanger-cli" "$BIN_DIR/sanger-cli"
ln -sf "$VENV_DIR/bin/sangercli" "$BIN_DIR/sangercli"

# PATH kontrolu ve kabuk profili guncellemesi
PATH_UPDATED=0
NEEDS_RELOAD=0
EXPORT_LINE='export PATH="$HOME/.local/bin:$PATH"'

case ":${PATH}:" in
    *":$BIN_DIR:"*)
        ;;
    *)
        NEEDS_RELOAD=1
        OS_NAME="$(uname -s)"
        SHELL_NAME="$(basename "${SHELL:-}")"

        if [ "$OS_NAME" = "Darwin" ] || [ "$SHELL_NAME" = "zsh" ] || [ -f "$HOME/.zshrc" ]; then
            touch "$HOME/.zshrc"
            if ! grep -Fq "$BIN_DIR" "$HOME/.zshrc" && ! grep -Fq '$HOME/.local/bin' "$HOME/.zshrc"; then
                {
                    echo ""
                    echo "# sanger-cli"
                    echo "$EXPORT_LINE"
                } >> "$HOME/.zshrc"
                PATH_UPDATED=1
                echo "  -> $HOME/.zshrc dosyasina PATH eklendi."
            fi
        fi

        if [ -f "$HOME/.bashrc" ]; then
            if ! grep -Fq "$BIN_DIR" "$HOME/.bashrc" && ! grep -Fq '$HOME/.local/bin' "$HOME/.bashrc"; then
                {
                    echo ""
                    echo "# sanger-cli"
                    echo "$EXPORT_LINE"
                } >> "$HOME/.bashrc"
                PATH_UPDATED=1
                echo "  -> $HOME/.bashrc dosyasina PATH eklendi."
            fi
        fi
        ;;
esac

echo ""
echo "=========================================="
echo "  Kurulum basariyla tamamlandi!"
echo "=========================================="
echo ""

if [ "$NEEDS_RELOAD" = "1" ]; then
    if [ "$(uname -s)" = "Darwin" ] || [ "$(basename "${SHELL:-}")" = "zsh" ]; then
        echo "Komutu hemen kullanabilmek icin asagidaki komutu calistirin (veya Terminali yeniden acin):"
        echo "  source ~/.zshrc"
    else
        echo "Komutu hemen kullanabilmek icin asagidaki komutu calistirin (veya Terminali yeniden acin):"
        echo "  source ~/.bashrc"
    fi
    echo ""
fi

echo "Hizli kullanim ornekleri:"
echo "  sanger-cli --help"
echo "  sanger-cli                      # Etkilesimli menu"
echo "  sanger-cli qc --help            # Kalite kontrol secenekleri"
echo "  sanger-cli recall --help        # Base recall secenekleri"
echo "  sanger-cli convert --help       # Format donusumu (.ab1 -> FASTA/FASTQ)"
echo "  sanger-cli assemble --help      # Ileri/geri okuma birlestirme"
echo "  sanger-cli variant --help       # Varyant cagrisi (TSV/VCF/Excel)"
echo "  sanger-cli report --help        # Interaktif HTML QC raporu"
echo "  sanger-cli blast --help         # NCBI BLAST ve Excel raporu"
echo ""
