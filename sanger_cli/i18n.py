"""Internationalization (i18n) support for sanger-cli (Turkish and English)."""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path
from typing import Any

SUPPORTED_LANGS = ("tr", "en")
DEFAULT_LANG = "tr"

_current_lang: str | None = None


def get_config_dir() -> Path:
    """Return the directory where user configuration is stored."""
    custom_dir = os.environ.get("SANGER_CLI_CONFIG_DIR", "").strip()
    if custom_dir:
        return Path(custom_dir)
    xdg_home = os.environ.get("XDG_CONFIG_HOME", "").strip()
    if xdg_home:
        return Path(xdg_home) / "sanger-cli"
    if os.name == "nt":
        appdata = os.environ.get("APPDATA", "").strip()
        if appdata:
            return Path(appdata) / "sanger-cli"
    return Path.home() / ".config" / "sanger-cli"


def get_config_path() -> Path:
    """Return the path to the user config.json file."""
    return get_config_dir() / "config.json"


def load_config() -> dict[str, Any]:
    """Load configuration dictionary from disk, returning {} if missing or invalid."""
    path = get_config_path()
    if not path.is_file():
        return {}
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
        return data if isinstance(data, dict) else {}
    except (OSError, json.JSONDecodeError):
        return {}


def save_config(data: dict[str, Any]) -> Path:
    """Persist configuration dictionary to disk."""
    path = get_config_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return path


def get_configured_lang() -> str | None:
    """Return the persisted language code if valid, otherwise None."""
    lang = str(load_config().get("lang", "")).strip().lower()
    return lang if lang in SUPPORTED_LANGS else None


def save_lang(lang: str) -> Path:
    """Persist the selected language code to the user config file."""
    normalized = _normalize_lang(lang)
    cfg = load_config()
    cfg["lang"] = normalized
    return save_config(cfg)


def _normalize_lang(lang: str) -> str:
    val = lang.strip().lower()
    if val not in SUPPORTED_LANGS:
        raise ValueError(f"Unsupported language: {lang!r}. Expected one of {SUPPORTED_LANGS}.")
    return val


def set_lang(lang: str, persist: bool = False) -> str:
    """Set the active language for the current process, optionally persisting it."""
    global _current_lang
    normalized = _normalize_lang(lang)
    _current_lang = normalized
    if persist:
        save_lang(normalized)
    return normalized


def get_lang() -> str:
    """Return the active language ('tr' or 'en')."""
    if _current_lang in SUPPORTED_LANGS:
        return _current_lang
    env_lang = os.environ.get("SANGER_CLI_LANG", "").strip().lower()
    if env_lang in SUPPORTED_LANGS:
        return env_lang
    cfg_lang = get_configured_lang()
    if cfg_lang in SUPPORTED_LANGS:
        return cfg_lang
    return DEFAULT_LANG


def _parse_lang_choice(raw: str) -> str | None:
    val = raw.strip().lower()
    if val in {"1", "tr", "türkçe", "turkce", "turkish"}:
        return "tr"
    if val in {"2", "en", "english", "ingilizce"}:
        return "en"
    return None


def prompt_language_selection() -> str:
    """Interactively ask the user to choose Turkish or English and persist it."""
    print("Hangi dili kullanmak istersiniz? / Which language would you like to use?")
    print("  1) Türkçe (tr)")
    print("  2) English (en)")
    while True:
        try:
            raw = input("Seçim / Choice [1/2]: ")
        except EOFError:
            return set_lang(DEFAULT_LANG, persist=True)
        chosen = _parse_lang_choice(raw)
        if chosen is not None:
            return set_lang(chosen, persist=True)
        print("Geçersiz seçim / Invalid choice. Lütfen 1 (tr) veya 2 (en) girin / Please enter 1 (tr) or 2 (en).")


def init_lang(cli_lang: str | None = None, interactive: bool | None = None) -> str:
    """Initialize active language from CLI flag, env var, config file, or first-run prompt."""
    if cli_lang:
        return set_lang(cli_lang, persist=False)
    env_lang = os.environ.get("SANGER_CLI_LANG", "").strip().lower()
    if env_lang in SUPPORTED_LANGS:
        return set_lang(env_lang, persist=False)
    cfg_lang = get_configured_lang()
    if cfg_lang in SUPPORTED_LANGS:
        return set_lang(cfg_lang, persist=False)

    is_tty = sys.stdin.isatty() if interactive is None else interactive
    if is_tty:
        return prompt_language_selection()
    return set_lang(DEFAULT_LANG, persist=False)


TR: dict[str, str] = {
    # qc.py
    "qc.fail.len": "Uzunluk < {min_len} bp ({length} bp)",
    "qc.fail.mean_qv": "Mean QV < {min_mean_qv:.1f} ({mean_qv:.2f})",
    "qc.fail.q20_pct": "Q20% < {min_q20_pct:.1f}% ({q20_pct:.2f}%)",
    "qc.fail.crl20": "CRL20 < {min_crl20} bp ({crl20} bp)",
    "qc.report.title": "SANGER (.ab1 / .fastq) KALITE KONTROL RAPORU - TUM ORNEKLER",
    "qc.report.folder": "Klasor: {dir_label}",
    "qc.report.thresholds": (
        "Esikler: Min Uzunluk={min_len} bp | Min Mean QV={min_mean_qv:.1f} | "
        "Min Q20%={min_q20_pct:.1f}% | Min CRL20={min_crl20} bp"
    ),
    "qc.report.summary": "Toplam: {total} | IYI: {passed_cnt} | KOTU: {failed_cnt}",
    "qc.report.col.no": "No",
    "qc.report.col.filename": "Dosya Adi",
    "qc.report.col.length": "Uzunluk",
    "qc.report.col.status": "Durum",
    "qc.status.pass": "IYI",
    "qc.status.fail": "KOTU",
    "qc.file.all": "kalite_raporu_tum_ornekler.txt",
    "qc.file.bad": "kotu_kaliteli_ornekler.txt",
    "qc.bad.title": "KOTU KALITELI SANGER ORNEKLERI RAPORU",
    "qc.bad.count": "Kotu Kaliteli Ornek Sayisi: {failed_cnt} / {total}",
    "qc.bad.none": "Tum ornekler kalite esiklerini gecti. Kotu kaliteli ornek bulunamadi.",
    "qc.bad.metrics": (
        "   Metrikler -> Uzunluk: {length} bp | Mean QV: {mean_qv:.2f} | "
        "Median QV: {median_qv:.1f} | Q20%: {q20_pct:.1f}% | "
        "Q30%: {q30_pct:.1f}% | CRL20: {crl20} bp | "
        "CleanPeak%: {cpk_disp} | N: {n_count}"
    ),
    "qc.bad.reasons": "   Basarisizlik Nedenleri: {reasons}",
    # recall.py
    "recall.err.no_traces": "{filename} içinde geçerli DATA 9-12 kromatogram izi bulunamadı.",
    # blast_excel.py
    "blast.sheet.summary": "Özet",
    "blast.sum.col.sample": "Örnek Adı",
    "blast.sum.col.length": "Uzunluk (bp)",
    "blast.sum.col.mean_qv": "Ort. QV",
    "blast.sum.col.q20": "Q>=20 (%)",
    "blast.sum.col.crl20": "CRL (Q20)",
    "blast.sum.col.clean_peak": "Temiz Pik (%)",
    "blast.sum.col.qc_status": "QC Durumu",
    "blast.sum.col.top1_acc": "Top-1 NCBI Kodu",
    "blast.sum.col.top1_species": "Top-1 Tür Adı",
    "blast.sum.col.top1_strain": "Top-1 Strain / İzolat",
    "blast.sum.col.top1_id": "Top-1 Benzerlik (%)",
    "blast.sum.col.top1_cov": "Top-1 Kapsama (%)",
    "blast.sum.col.top1_eval": "Top-1 E-value",
    "blast.sum.col.error": "Hata",
    "blast.samp.col.rank": "Sıra",
    "blast.samp.col.acc": "NCBI Kodu (Accession)",
    "blast.samp.col.species": "Tür Adı",
    "blast.samp.col.strain": "Strain / İzolat",
    "blast.samp.col.id": "Benzerlik (%)",
    "blast.samp.col.cov": "Kapsama (Query Cover %)",
    "blast.samp.col.eval": "E-value",
    "blast.samp.col.bitscore": "Bit Score",
    "blast.samp.col.align_len": "Hizalama Uzunluğu",
    "blast.samp.col.title": "Tam Başlık (Hit Title)",
    "blast.err.label": "HATA",
    "blast.no_match": "Eşleşme bulunamadı",
    "blast.banner": (
        "Örnek: {sample_name} | Uzunluk: {seq_length} bp | "
        "Ort. QV: {qv_str} | Q>=20: {q20_str} | CRL20: {crl_str} | "
        "Temiz Pik: {cpk_str} | Durum: {qc_status_val}"
    ),
    "blast.banner_provider": " | Sağlayıcı: {provider_label} ({db_label})",
    # blast_providers.py
    "blast.prov.ncbi.name": "NCBI BLAST",
    "blast.prov.ncbi.desc": "Genel Nükleotid / ITS / 16S",
    "blast.prov.bold.name": "BOLD Systems",
    "blast.prov.bold.desc": "Hayvan COI, Bitki rbcL/matK, Mantar ITS DNA Barkodlama",
    "blast.prov.ebi.name": "EMBL-EBI (ENA) BLAST",
    "blast.prov.ebi.desc": "Genel Nükleotid / Protein – INSDC",
    "blast.prov.rnacentral.name": "RNAcentral (rRNA / SILVA / RDP)",
    "blast.prov.rnacentral.desc": "16S / 18S / 28S rRNA, ITS & ncRNA (Online)",
    "blast.prov.unite.name": "UNITE (Offline)",
    "blast.prov.unite.desc": "Mantar – ITS",
    "blast.prov.silva.name": "SILVA (Offline)",
    "blast.prov.silva.desc": "Bakteri / Arke / Ökaryot – 16S / 18S / 28S rRNA",
    "blast.prov.gtdb.name": "GTDB (Genome Taxonomy Database) (Offline)",
    "blast.prov.gtdb.desc": "Bakteri & Arke",
    "blast.prov.ezbiocloud.name": "EzBioCloud",
    "blast.prov.ezbiocloud.desc": "Bakteri & Arke – 16S rRNA",
    "blast.custom.desc_local": "Özel Lokal Veritabanı",
    "blast.custom.desc_remote": "Özel Uzak Veritabanı",
    "blast.menu.provider_title": "\n--- BLAST Veritabanı / Sağlayıcı Seçimi ---",
    "blast.menu.provider_prompt": "Sağlayıcı no [1]: ",
    "blast.menu.subdb_title": "\n--- {provider} Veritabanı Seçimi ---",
    "blast.menu.subdb_prompt": "Veritabanı no [1]: ",
    "blast.subdb.ebi.em_ncr_std_pro": "Nükleotid / rRNA | Prokaryot 16S/23S rRNA (Protein değil) — Yüksek detay, Çok Hızlı",
    "blast.subdb.ebi.em_std_pro": "Nükleotid / Genom | Prokaryot Standart Dizileri: Bakteri & Arke (Protein değil) — Geniş kapsam, Hızlı",
    "blast.subdb.ebi.em_ncr_std_fun": "Nükleotid / rRNA | Mantar rRNA / Kodlamayan RNA (Protein değil) — Yüksek detay, Çok Hızlı",
    "blast.subdb.ebi.em_std_fun": "Nükleotid / Genom | Mantar Standart Dizileri: Fungi (Protein değil) — Geniş kapsam, Hızlı",
    "blast.subdb.ebi.em_std_pln": "Nükleotid / Genom | Bitki Standart Dizileri: Plants (Protein değil) — Geniş kapsam, Hızlı",
    "blast.subdb.ebi.em_all": "Nükleotid / Tüm Genomlar | Tüm ENA Nükleotid Arşivi (Protein değil) — En geniş kapsam, Yavaş",
    "blast.subdb.ebi.em_pro": "Nükleotid / Genom | Prokaryotlar: Bakteri & Arke (Protein değil) — Geniş kapsam, Hızlı",
    "blast.subdb.ebi.em_fun": "Nükleotid / Genom | Mantarlar / Fungi (Protein değil) — Geniş kapsam, Hızlı",
    "blast.subdb.ebi.em_pln": "Nükleotid / Genom | Bitkiler / Plants (Protein değil) — Geniş kapsam, Hızlı",
    "blast.subdb.ebi.em_ncr_std": "Nükleotid / rRNA | Kodlamayan RNA / rRNA / tRNA (Protein değil) — Yüksek detay, Çok Hızlı",
    "blast.subdb.bold.COX1": "DNA Barkod / Nükleotid | Hayvan COI (Sitokrom c Oksidaz I, Protein değil) — Tüm kayıtlar, Tür düzeyi detay, Hızlı",
    "blast.subdb.bold.COX1_SPECIES": "DNA Barkod / Nükleotid | Hayvan COI Tür Referansları (Protein değil) — Doğrulanmış tür düzeyi detay, Çok Hızlı",
    "blast.subdb.bold.COX1_SPECIES_PUBLIC": "DNA Barkod / Nükleotid | Hayvan COI Kamuya Açık Tür Kayıtları (Protein değil) — Açık tür düzeyi detay, Çok Hızlı",
    "blast.subdb.bold.ITS": "DNA Barkod / Nükleotid | Mantar ITS1/ITS2 rDNA Bölgesi (Protein değil) — Tür düzeyi detay, Hızlı",
    "blast.subdb.bold.RBCL": "DNA Barkod / Nükleotid | Bitki rbcL Kloroplast Geni (Protein değil) — Tür düzeyi detay, Hızlı",
    "blast.subdb.bold.MATK": "DNA Barkod / Nükleotid | Bitki matK Kloroplast Geni (Protein değil) — Yüksek tür düzeyi detay, Hızlı",
    "blast.subdb.rnacentral.whitelist-rrna-0": "rRNA Hedefli (16S / 18S / 28S — Hızlı)",
    "blast.subdb.rnacentral.all": "Tüm RNAcentral Veritabanları (163 parça — Kapsamlı, Yavaş)",
    "blast.summary.title": "SANGER-CLI BLAST TOP-10 OZETI",
    "blast.menu.saved_path": "[i] Kayıtlı veritabanı yolu: {path}",
    "blast.menu.db_path_prompt": "Lokal FASTA / BLAST DB yolu [{default}]: ",
    "blast.menu.db_path_req": "Lokal FASTA / BLAST DB yolu: ",
    "blast.menu.save_cfg": "Bu yolu config.json içine kaydet? [E/h]: ",
    "blast.menu.ez_mode_title": "\n--- EzBioCloud Bağlantı Yöntemi ---",
    "blast.menu.ez_mode_api": "  1  EzBioCloud API Key ile sorgula",
    "blast.menu.ez_mode_local": "  2  Lokal 16S FASTA dosyası ile sorgula",
    "blast.menu.api_key_prompt": "EzBioCloud API Key [{default}]: ",
    "blast.menu.api_key_req": "EzBioCloud API Key: ",
    "blast.menu.hits_prompt": "Örnek başına maksimum eşleşme sayısı [10]: ",
    "blast.menu.out_xlsx": "Çıktı Excel dosya adı [blast_sonuclari.xlsx]: ",
    "blast.menu.starting": "\n[*] {count} örnek için {provider} ({db}) başlatılıyor (paralel işçi: {workers})...",
    "blast.menu.querying": "  [{idx}/{total}] Sorgulanıyor: {name} ...",
    # settings menu
    "settings.menu.title": "\n--- Ayarlar ---",
    "settings.menu.1": "  1  Dil Değiştir (TR / EN)",
    "settings.menu.2": "  2  Yeni BLAST Veritabanı Ekle",
    "settings.menu.3": "  3  Özel Veritabanlarını Yönet (Listele / Sil)",
    "settings.menu.4": "  4  BLAST E-posta Adresi",
    "settings.menu.5": "  5  Görünüm Modu (Basit / Kompleks)",
    "settings.menu.back": "  0  Ana Menüye Dön",
    "settings.menu.invalid": "[!] Geçersiz seçim, lütfen 0-5 girin.",
    "settings.email.current": "[i] Mevcut: {email} ({mode})",
    "settings.email.mode_auto": "Otomatik",
    "settings.email.mode_custom": "Özel",
    "settings.email.prompt": "E-posta adresi girin (otomatik varsayılan için Enter veya 'auto'): ",
    "settings.email.saved": "[+] BLAST e-posta adresi kaydedildi: {email}",
    "settings.email.reset": "[+] BLAST e-posta adresi otomatik varsayılana sıfırlandı ({email}).",
    "settings.email.invalid": "[!] Geçersiz e-posta adresi formatı (ör. kullanici@kurum.edu).",
    "settings.db.name_prompt": "Veritabanı Adı (ör. MyLab ITS): ",
    "settings.db.name_empty": "[!] Veritabanı adı boş olamaz.",
    "settings.db.desc_prompt": "Açıklama (opsiyonel, parantez içinde gösterilir): ",
    "settings.db.path_prompt": "Lokal Veritabanı Yolu (.fasta/.fa/.fna veya BLAST DB, uzak API için boş bırakın): ",
    "settings.db.url_prompt": "Uzak REST API URL (opsiyonel): ",
    "settings.db.path_or_url_req": "[!] Lokal veritabanı yolu veya REST API URL'den en az biri girilmelidir.",
    "settings.db.added": "[+] Özel BLAST veritabanı eklendi: {name} (id: {db_id})",
    "settings.db.list_title": "\n--- Kayıtlı Özel BLAST Veritabanları ---",
    "settings.db.none": "[i] Henüz kayıtlı özel BLAST veritabanı yok.",
    "settings.db.remove_prompt": "Silmek istediğiniz veritabanı no (iptal için 0 / Enter): ",
    "settings.db.removed": "[+] Özel veritabanı silindi: {name} (id: {db_id})",
    "settings.db.invalid_choice": "[!] Geçersiz veritabanı numarası.",
    "settings.db.path_label": "Yol",
    "settings.db.url_label": "URL",
    # cli.py
    "cli.menu.1": "  1  Kalite Analizi (QC)   — .ab1 / .fastq (klasör, çoklu, tek dosya)",
    "cli.menu.h": "  H  Hızlı QC              — Tüm klasörü tek tuşla analiz et",
    "cli.menu.2": "  2  Base Recall           — Çoklu seçim + interaktif parametreler (base_recall/)",
    "cli.menu.3": "  3  Format Dönüştür       — .ab1 -> fasta/ | fastq/, .fasta -> fastq/",
    "cli.menu.4": "  4  BLAST                 — Top 10 tür + okuma kalitesi (.xlsx)",
    "cli.menu.5": "  5  QC & Klasör Ayarları  — QC eşikleri ve çalışma klasörü",
    "cli.menu.6": "  6  Ayarlar               — Dil ve özel BLAST veritabanları",
    "cli.menu.7": "  7  Klasör Gezgini (İçeriği Gör / Klasör Değiştir)",
    "menu.main.opt8": "  8  F+R Konsensüs Birleştir — İleri/geri okumaları birleştir (assemble)",
    "menu.main.opt9": "  9  Varyant Çağırma       — Referans FASTA ile SNP/InDel analizi (variant)",
    "menu.main.opt10": " 10  HTML/SVG Rapor        — 96-well plaka + kromatogram raporu (report)",
    "cli.menu.help": "  ?  Yardım                — Komut satırı ve kullanım özeti",
    "cli.menu.exit": "  0  Çıkış",
    "cli.menu.shortcuts": "  Kısayollar: ls/dir (içerik) | .. (üst klasör) | cd <yol> (klasör değiştir)",
    "cli.menu.prompt": "Seçim: ",
    "cli.menu.bye": "Çıkılıyor. İyi çalışmalar!",
    "cli.menu.invalid": "[!] Geçersiz seçim, lütfen 0-10, H, ?, ls, .. veya cd <yol> girin.",
    "menu.assemble.title": "\n--- F+R Konsensüs Birleştirme (assemble) ---",
    "menu.assemble.mode_auto": "  1  Klasördeki tüm F+R çiftlerini otomatik eşleştir ve birleştir",
    "menu.assemble.mode_pair": "  2  İki dosya yolunu manuel seç (Forward + Reverse)",
    "menu.assemble.mode_back": "  0  Ana Menüye Dön",
    "menu.assemble.prompt": "Seçim [1]: ",
    "menu.assemble.fwd_prompt": "Forward (.ab1/.fastq/.fasta) dosya yolu: ",
    "menu.assemble.rev_prompt": "Reverse (.ab1/.fastq/.fasta) dosya yolu: ",
    "menu.assemble.overlap_prompt": "Minimum örtüşme (bp) [20]: ",
    "menu.assemble.identity_prompt": "Minimum benzerlik oranı (0.0-1.0) [0.75]: ",
    "menu.assemble.out_dir_prompt": "Çıktı klasörü [consensus]: ",
    "menu.assemble.no_pairs": "[i] Klasörde eşleşen F+R okuma çifti bulunamadı.",
    "menu.assemble.done_pair": "[+] Konsensüs üretildi: {length} bp (örtüşme={overlap} bp, benzerlik={identity:.1%}) -> {out_dir}",
    "menu.assemble.done_batch": "[+] {count} çift birleştirildi -> {out_dir}",
    "menu.assemble.err": "[!] Birleştirme hatası: {err}",
    "menu.variant.title": "\n--- Varyant Çağırma (variant) ---",
    "menu.variant.ref_prompt": "Referans FASTA dosya yolu: ",
    "menu.variant.ref_not_found": "[!] Referans FASTA bulunamadı: {path}",
    "menu.variant.sample_prompt": "Örnek dosya yolları (virgül/boşlukla ayrılmış, veya boş = klasördeki tümü): ",
    "menu.variant.sample_not_found": "[!] Geçerli örnek dosyası bulunamadı.",
    "menu.variant.format_prompt": "Çıktı formatı (tsv/vcf/xlsx/all) [all]: ",
    "menu.variant.out_dir_prompt": "Çıktı klasörü [variants]: ",
    "menu.variant.done": "[+] {sample}: {count} varyant çağrıldı (TSV/VCF/XLSX -> {out_dir})",
    "menu.variant.err": "[!] Varyant çağırma hatası: {err}",
    "menu.report.title": "\n--- Etkileşimli HTML/SVG Rapor (report) ---",
    "menu.report.out_prompt": "Çıktı HTML dosya adı [sanger_report.html]: ",
    "menu.report.max_traces_prompt": "Maksimum gömülecek kromatogram izi [96]: ",
    "menu.report.done": "[+] HTML/SVG raporu oluşturuldu: {path}",
    "menu.report.err": "[!] Rapor oluşturma hatası: {err}",
    "cli.header.folder": "Klasör",
    "cli.header.summary": "  İçerik: {subdirs} klasör | {total_files} dosya (.ab1: {ab1}, .fastq: {fastq}, .fasta: {fasta}, .xlsx: {xlsx}, .txt: {txt}, diğer: {other})",
    "cli.header.thresholds": "  QC Eşikleri: Len>={min_len} bp  |  MeanQV>={min_mean_qv:.1f}  |  Q20%>={min_q20_pct:.1f}%  |  CRL20>={min_crl20} bp",
    "nav.cd.changed": "[+] Çalışma klasörü değiştirildi: {path}",
    "nav.cd.not_found": "[!] Klasör bulunamadı veya geçersiz yol: {raw}",
    "nav.cd.at_root": "[i] Zaten en üst (kök) klasördesiniz: {path}",
    "nav.explorer.title": "\n--- Klasör Gezgini (pwd: {path}) ---",
    "nav.list.pwd": "\n[Klasör] {path}",
    "nav.list.subdirs_title": "  Alt Klasörler ({count}):",
    "nav.list.no_subdirs": "  Alt Klasörler: (yok)",
    "nav.list.files_title": "  Dosyalar ({count}):",
    "nav.list.no_files": "  Dosyalar: (yok)",
    "nav.list.summary": "  Özet: .ab1={ab1}, .fastq={fastq}, .fasta={fasta}, .xlsx={xlsx}, .txt={txt}, diğer={other}",
    "nav.list.permission_denied": "[!] Klasör içeriği okunamadı (izin reddedildi): {path}",
    "nav.explorer.menu.1": "  1  Alt klasöre gir (veya doğrudan d1, d2... yazın)",
    "nav.explorer.menu.2": "  2  Üst klasöre çık (..)",
    "nav.explorer.menu.3": "  3  Yol yazarak klasöre git (~, göreli yol veya sürükle-bırak)",
    "nav.explorer.menu.4": "  4  Ev klasörüne git (~)",
    "nav.explorer.menu.5": "  5  Yeni klasör oluştur",
    "nav.explorer.menu.6": "  6  Gizli dosyaları göster/gizle (Şu an: {state})",
    "nav.explorer.menu.0": "  0  Bu klasörle Ana Menüye Dön",
    "nav.state.shown": "Açık",
    "nav.state.hidden": "Gizli",
    "nav.explorer.subdir_prompt": "Alt klasör numarası (ör. 1 veya d1, iptal için Enter): ",
    "nav.explorer.no_subdirs_to_enter": "[i] Girilecek alt klasör bulunmuyor.",
    "nav.explorer.invalid_subdir": "[!] Geçersiz alt klasör seçimi.",
    "nav.explorer.path_prompt": "Klasör yolu (~, göreli yol veya sürükle-bırak): ",
    "nav.explorer.mkdir_prompt": "Yeni klasör adı (veya yolu): ",
    "nav.explorer.mkdir_empty": "[!] Klasör adı boş olamaz.",
    "nav.explorer.mkdir_exists": "[!] Klasör zaten mevcut: {path}",
    "nav.explorer.mkdir_created": "[+] Klasör oluşturuldu: {path}",
    "nav.explorer.mkdir_enter_prompt": "Yeni oluşturulan klasöre girilsin mi? [E/h]: ",
    "nav.explorer.mkdir_error": "[!] Klasör oluşturulamadı ({err}): {path}",
    "nav.explorer.hidden_toggled": "[i] Gizli dosyalar: {state}",
    "nav.explorer.invalid": "[!] Geçersiz seçim. 0-6, d<N>, .., ~ veya cd <yol> girin.",
    "nav.explorer.perm_error": "[!] Klasöre erişim izni yok: {path}",
    "cli.lang.changed": "[+] Dil güncellendi: {lang}",
    "cli.err.invalid_dir": "[!] Geçerli bir klasör değil: {work_dir}",
    "cli.err.no_blast_files": "[!] Klasörde .ab1, .fastq veya .fasta dosyası bulunamadı.",
    "cli.msg.reports": "\n[+] Raporlar: {r0} | {r1}",
    "cli.msg.converted": "[+] {count} dosya dönüştürüldü -> {dest}",
    "cli.arg.lang_help": "Arayüz ve çıktı dili (tr veya en)",
    "cli.parser.desc": "Sanger (.ab1 / .fastq) kalite kontrol, base recall, format dönüşümü ve NCBI BLAST aracı",
    "cli.parser.dir_help": "Çalışma klasörü (varsayılan: mevcut klasör)",
    "cli.parser.qc_help": "Klasördeki tüm .ab1/.fastq dosyaları için QC analizi çalıştır",
    "cli.parser.qc_files_help": "Belirtilen .ab1/.fastq dosyaları için QC analizi çalıştır",
    "cli.parser.convert_help": "Toplu format dönüşümü",
    "cli.parser.min_q_help": "ab1_to_fasta için minimum Phred skoru",
    "cli.parser.default_q_help": "fasta_to_fastq için sabit Phred skoru",
    "cli.parser.blast_help": "Klasördeki örnekler için BLAST çalıştır ve Excel üret",
    "cli.parser.provider_help": "BLAST sağlayıcısı",
    "cli.parser.db_help": "BLAST veritabanı",
    "cli.parser.db_path_help": "Lokal FASTA veya BLAST DB yolu (unite/silva/gtdb/ezbiocloud veya özel DB)",
    "cli.parser.api_key_help": "API anahtarı (ör. EzBioCloud)",
    "cli.parser.workers_help": "Paralel sorgu işçi sayısı (varsayılan: CPU'ya göre otomatik)",
    "cli.parser.hits_help": "Örnek başına maksimum BLAST sonucu",
    "cli.parser.out_xlsx_help": "BLAST Excel çıktı dosya adı",
    "cli.epilog": (
        "Alt Komutlar:\n"
        "  qc        Kalite kontrol analizi (.ab1 / .fastq) ve rapor üretimi\n"
        "  recall    İz bazlı base re-calling (base_recall/ çıktıları)\n"
        "  convert   Toplu veya tekli format dönüşümü (ab12fasta, ab12fastq, fasta2fastq)\n"
        "  blast     NCBI BLAST sorgusu ve Top-10 Excel (.xlsx) raporu\n\n"
        "Etkileşimli Mod:\n"
        "  sanger-cli                     Mevcut klasörde etkileşimli menüyü açar\n"
        "  sanger-cli /veri/klasoru       Belirtilen klasörde etkileşimli menüyü açar\n\n"
        "Örnekler:\n"
        "  sanger-cli qc -d ./ornekler --min-qv 25\n"
        "  sanger-cli qc ornek1.ab1 ornek2.fastq --no-txt\n"
        "  sanger-cli recall bozuk.ab1 --mode full_trace --curv-weight 2.0\n"
        "  sanger-cli convert ab12fasta -d ./ornekler --min-q 20\n"
        "  sanger-cli blast -d ./ornekler --db its_refseq_fungi --hits 10 -o sonuc.xlsx\n\n"
        "Alt komut ayrıntıları için:\n"
        "  sanger-cli <komut> --help   (ör: sanger-cli qc --help)\n"
    ),
    # interactive menus: qc, recall, convert
    "menu.invalid_choice": "[!] Geçersiz seçim.",
    "menu.qc.title": "\n--- Kalite Analizi (QC) ---",
    "menu.qc.opt1": "  1  Tüm Klasör      — .ab1 ve .fastq/.fq dosyalarını analiz et",
    "menu.qc.opt2": "  2  Çoklu Seçim     — Klasörden seç (1,3,5 | 1-4 | hepsi)",
    "menu.qc.opt3": "  3  Tek Dosya       — Yol gir veya listeden seç",
    "menu.qc.back": "  0  Geri",
    "menu.qc.choice": "Seçim [1]: ",
    "menu.qc.no_files": "\n[!] Klasörde .ab1 veya .fastq/.fq dosyası bulunamadı.",
    "menu.qc.files_title": "\n--- Klasördeki Dosyalar ---",
    "menu.qc.multi_prompt": "Seçim ('1,3,5' | '1-4' | 'hepsi'): ",
    "menu.qc.none_selected": "[!] Hiçbir dosya seçilmedi.",
    "menu.qc.selected_report_file": "kalite_secili_ozeti.txt",
    "menu.qc.single_report_file": "{stem}_qc_ozeti.txt",
    "menu.qc.path_prompt": "Dosya yolu girin (klasörden seçmek için boş bırakın): ",
    "menu.qc.file_not_found": "[!] Dosya bulunamadı: {path}",
    "menu.qc.unsupported_ext": "[!] Desteklenmeyen uzantı: {ext} (desteklenen: .ab1, .fastq, .fq)",
    "menu.qc.single_title": "\n--- Tek Dosya Seçimi ---",
    "menu.qc.file_num_prompt": "Dosya numarası: ",
    "menu.qc.invalid_file_num": "[!] Geçersiz dosya numarası.",
    "menu.recall.no_ab1": "\n[!] Klasörde orijinal .ab1 dosyası bulunamadı.",
    "menu.recall.examples": "\nSeçim örnekleri: '1,3,5' | '1-4' | 'hepsi' | 'kotuler'",
    "menu.recall.prompt": "Recall uygulanacak örnek(ler): ",
    "menu.recall.none_selected": "[!] Hiçbir örnek seçilmedi.",
    "menu.recall.selected": "\n[*] Seçilen örnekler ({count}): {names}",
    "menu.recall.report_title": "SANGER-CLI BASE RECALL OZETI",
    "menu.recall.report_folder": "Klasör: {work_dir}",
    "menu.recall.report_params": "Mod: {start_mode} | CurvWeight: {curv_weight} | MinAmp: {min_amp}",
    "menu.recall.starting": "\n[*] {count} örnek için Base Recall başlatılıyor (mod: {mode})...",
    "menu.recall.result_line": "  [+] {filename}: {orig_len} bp -> {rec_len} bp (+{rescued_len} baz, spacing={spacing})",
    "menu.recall.err_line": "  [!] {filename} hata: {err}",
    "menu.recall.report_file": "base_recall_ozeti.txt",
    "menu.convert.title": "\n--- Format Dönüşümü ---",
    "menu.convert.out_dirs": "Çıktı klasörleri: {fasta_dir} | {fastq_dir}",
    "menu.convert.opt1": "  1  .ab1   -> fasta/   (isteğe bağlı kalite kırpma)",
    "menu.convert.opt2": "  2  .ab1   -> fastq/   (gerçek PCON Phred+33)",
    "menu.convert.opt3": "  3  .fasta -> fastq/   (sabit Phred+33)",
    "menu.convert.back": "  0  Geri",
    "menu.convert.choice": "Seçim: ",
    "menu.convert.report_title": "SANGER-CLI FORMAT DONUSUM OZETI",
    "menu.convert.report_folder": "Klasör: {work_dir}",
    "menu.convert.no_ab1": "[!] Klasörde .ab1 dosyası yok.",
    "menu.convert.ab1_prompt": "Seçim ('hepsi' veya numara/aralık ör: 1,2): ",
    "menu.convert.min_q_prompt": "Minimum kalite kırpma eşiği (min_q, 0 = kırpma yok) [0]: ",
    "menu.convert.summary_ab1_fasta": "Dönüşüm: .ab1 -> fasta/ (min_q={min_q})",
    "menu.convert.summary_ab1_fastq": "Dönüşüm: .ab1 -> fastq/ (gerçek PCON Phred+33)",
    "menu.convert.no_fasta": "[!] Klasörde (veya fasta/ alt klasöründe) .fasta/.fas/.fa/.fna dosyası yok.",
    "menu.convert.fasta_prompt": "Seçim ('hepsi' veya numara/aralık): ",
    "menu.convert.default_q_prompt": "Varsayılan Phred kalite skoru (default_q) [40]: ",
    "menu.convert.summary_fasta_fastq": "Dönüşüm: .fasta -> fastq/ (default_q={default_q})",
    "menu.convert.report_file": "format_donusum_ozeti.txt",
    # updater.py & update subcommand
    "update.checking": "[*] Mevcut sürüm: {current} — güncellemeler kontrol ediliyor...",
    "update.check_failed": "[!] Güncelleme bilgisi alınamadı (ağ hatası veya release bulunamadı).",
    "update.available": "[+] Yeni sürüm mevcut: {latest} (mevcut: {current}). Güncellemek için 'sanger-cli update' çalıştırın.",
    "update.up_to_date": "[+] sanger-cli zaten güncel (sürüm {current}).",
    "update.installing_source": "[*] Özel kaynaktan güncelleniyor: {source}",
    "update.installing_target": "[*] Paket güncelleniyor: {target}",
    "update.git_failed": "[!] Git durumu kontrol edilemedi.",
    "update.git_dirty": "[!] Çalışma ağacında kaydedilmemiş değişiklikler var ({repo}). Üzerine yazmamak için güncelleme durduruldu; zorlamak için --force kullanın.",
    "update.git_pulling": "[*] Git deposu güncelleniyor (origin/main): {repo}",
    "update.git_pull_failed": "[!] 'git pull --ff-only origin main' başarısız oldu.",
    "update.failed": "[!] Güncelleme başarısız oldu (çıkış kodu: {code}).",
    "update.verified": "[+] Güncelleme tamamlandı ve doğrulandı: {version}",
    "update.cli.help": "sanger-cli'ı en son sürüme günceller",
    "update.cli.desc": "Mevcut Python ortamında sanger-cli paketini kullanıcı ayarlarına dokunmadan günceller.",
    "update.cli.check_help": "Yalnızca yeni sürüm olup olmadığını kontrol et, kurulum yapma",
    "update.cli.force_help": "Güncel olsa bile yeniden kur veya kirli git ağacında devam et",
    "update.cli.pure_python_help": "Derleme sırasında SANGER_CLI_PURE_PYTHON=1 ayarla (Rust uzantısı olmadan)",
    "update.cli.source_help": "Özel bir pip kurulum kaynağı (URL veya yerel dizin/wheel yolu)",
    # Dual-mode UI (Basic / Complex) & Settings
    "cli.arg.ui_help": "Arayüz görünüm modu (basic veya complex; varsayılan: basic)",
    "settings.ui.title": "\n--- Görünüm Modu ---",
    "settings.ui.current": "[i] Mevcut görünüm: {mode}",
    "settings.ui.opt1": "  1  Basit Görünüm    (Sade, yeni başlayan dostu + canlı dizi)",
    "settings.ui.opt2": "  2  Kompleks Görünüm (KPI kartları, 4 kanallı kromatogram, 96-kuyu plaka)",
    "settings.ui.prompt": "Seçim [1/2, iptal için Enter]: ",
    "settings.ui.invalid": "[!] Geçersiz seçim. Lütfen 1 (Basit) veya 2 (Kompleks) girin.",
    "settings.ui.changed": "[+] Görünüm modu güncellendi: {mode}",
    "settings.ui.mode.basic": "Basit",
    "settings.ui.mode.complex": "Kompleks",
    "ui.quality.high": "Yüksek",
    "ui.quality.medium": "Orta",
    "ui.quality.low": "Düşük",
    "ui.quality.high_l": "yüksek",
    "ui.quality.medium_l": "orta",
    "ui.quality.low_l": "düşük",
    "ui.hint.short_noisy": "kısa/gürültülü",
    "ui.hint.short": "kısa okuma",
    "ui.hint.noisy": "gürültülü",
    "ui.hint.mixed": "karışık pik",
    "ui.qc.empty": "[!] Analiz edilecek .ab1 veya .fastq/.fq dosyası bulunamadı.",
    "ui.summary.good": "{count} iyi",
    "ui.summary.warn": "{count} orta",
    "ui.summary.bad": "{count} düşük",
    "ui.basic.folder_label": "Klasör ",
    "ui.basic.content_label": "İçerik ",
    "ui.basic.content_summary": "{total} dosya (.ab1: {ab1}, .fastq: {fastq}, .fasta: {fasta})",
    "ui.basic.prompt_heading": "NE YAPMAK İSTİYORSUNUZ?",
    "ui.basic.m1": "Kalite Kontrol (QC)      — Okumalar iyi mi kötü mü kontrol et (H: Hızlı)",
    "ui.basic.m2": "Düşük Kaliteyi Kurtar    — Bozuk veya kısa dizileri yeniden oku",
    "ui.basic.m3": "Format Dönüştür          — .ab1 -> FASTA / FASTQ çevir",
    "ui.basic.m4": "Tür Tespiti (BLAST)      — Örneklerin türünü bul ve Excel oluştur",
    "ui.basic.m10": "Görsel Rapor Oluştur     — Tarayıcıda açılan özet rapor hazırla",
    "ui.basic.m6": "Ayarlar                  — Dil, Görünüm (Basit/Kompleks), BLAST DB",
    "ui.basic.m7": "Klasör Gezgini (İçeriği Gör / Klasör Değiştir)",
    "ui.basic.mg": "Gelişmiş araçlar         (5: Eşikler · 8: F+R · 9: Varyant · T: Dizi · P: Pipeline)",
    "ui.basic.mv": "Kompleks görünüme geç",
    "ui.basic.mhelp": "Yardım",
    "ui.basic.m0": "Çıkış",
    "ui.basic.qc_breadcrumb": "sanger-cli > Kalite Kontrol  (Basit Görünüm)",
    "ui.basic.col_sample": "Örnek",
    "ui.basic.col_len": "Uzunluk",
    "ui.basic.col_quality": "Kalite",
    "ui.basic.col_status": "Durum",
    "ui.basic.unit_base": "baz",
    "ui.basic.summary_label": "Özet",
    "ui.basic.seq_header": "Seçili Dizi: {filename}  ({start}-{end}. baz)",
    "ui.basic.no_trace": "Seçili örnek için dizi önizlemesi yüklenemedi.",
    "ui.basic.recall_cta": "{count} düşük kaliteli örnek bulundu. Kurtarmayı denemek ister misiniz? ([r])",
    "ui.basic.qc_keys": "[↑/↓] Örnek seç   [←/→] Kaydır   [r] Kurtar   [d] Kompleks görünüm   [s] Kaydet   [Enter] Devam",
    "ui.complex.grp1": "1. KALİTE & İNCELEME",
    "ui.complex.grp2": "2. DİZİ İŞLEME",
    "ui.complex.grp3": "3. TANIMLAMA & RAPOR",
    "ui.complex.grp4": "4. ÇALIŞMA ALANI",
    "ui.complex.m1": "Kalite Kontrol (QC)      — .ab1 / .fastq (klasör, çoklu, tek dosya)",
    "ui.complex.mh": "Hızlı QC                 — Tüm klasörü tek tuşla analiz et",
    "ui.complex.m2": "Base Recall              — Kromatogram tabanlı yeniden çağırma",
    "ui.complex.mt": "Kromatogram İzle (trace) — Terminalde 4 kanallı dizi ve kalite izi",
    "ui.complex.m3": "Format Dönüştür          — .ab1 -> fasta/ | fastq/, .fasta -> fastq/",
    "ui.complex.m8": "F+R Konsensüs Birleştir  — İleri/geri okumaları birleştir (assemble)",
    "ui.complex.m9": "Varyant Çağırma          — Referans FASTA ile SNP/InDel/CDS (variant)",
    "ui.complex.m4": "BLAST                    — Top 10 tür + okuma kalitesi (.xlsx)",
    "ui.complex.m10": "HTML/SVG Rapor           — 96-well plaka + kromatogram raporu (report)",
    "ui.complex.m5": "QC & Klasör Ayarları     — QC eşikleri ve çalışma klasörü",
    "ui.complex.m6": "Ayarlar                  — Dil, Görünüm Modu ve özel BLAST DB",
    "ui.complex.m7": "Klasör Gezgini (İçeriği Gör / Klasör Değiştir)",
    "ui.complex.mg": "Gelişmiş Araçlar         — Pipeline, Tarama, Dekonvolüsyon, Dışa Aktar, Tanı",
    "ui.complex.mv": "Basit görünüme geç",
    "ui.complex.mhelp": "Yardım                   — Komut satırı ve kullanım özeti",
    "ui.complex.m0": "Çıkış",
    "ui.complex.kpi_total": "TOPLAM ÖRNEK",
    "ui.complex.kpi_files": "Dosya",
    "ui.complex.kpi_pass": "PASS (İYİ)",
    "ui.complex.kpi_fail": "FAIL (KÖTÜ)",
    "ui.complex.kpi_recall_hint": "Recall Önerilir",
    "ui.complex.kpi_qv_crl": "ORT. QV / CRL20",
    "ui.complex.col_well": "Kuyu",
    "ui.complex.col_file": "Dosya Adı",
    "ui.complex.col_len": "Uz.",
    "ui.complex.col_qv": "MeanQV",
    "ui.complex.col_q20": "Q20%",
    "ui.complex.col_crl": "CRL20",
    "ui.complex.col_cpk": "TemizPk",
    "ui.complex.col_status": "Durum",
    "ui.complex.chrom_title": "Kromatogram: {filename} ({start}-{end} bp)",
    "ui.complex.chrom_empty": "Kromatogram",
    "ui.complex.plate_title": "96-Kuyucuk Plaka Özeti",
    "ui.complex.plate_selected": "Seçili: {well}",
    "ui.complex.detail_title": "Seçili Örnek: {well}",
    "ui.complex.detail_file": "Dosya",
    "ui.complex.detail_len": "Uzunluk",
    "ui.complex.detail_qv": "Mean QV",
    "ui.complex.detail_q20": "Q20%",
    "ui.complex.detail_crl": "CRL20",
    "ui.complex.detail_cpk": "TemizPik",
    "ui.complex.detail_hint": "Öneri",
    "ui.complex.detail_ok": "Temiz okuma (uygun)",
    "ui.trace.row_base": "Baz",
    "ui.trace.row_sig": "Pik",
    "ui.trace.row_qv": "QV",
    "ui.trace.row_het": "Het",
    "ui.complex.qc_keys": "[↑/↓] Gezin   [←/→] Kaydır   [w] Kuyu Taşı   [r] Kötüleri Recall   [d] Basit görünüm   [s] Kaydet   [Enter] Devam",
    "ui.complex.well_prompt": "Yeni kuyu ({filename}, şu an {well}) [A01-H12, sıfırla=reset, Enter=iptal]: ",
    "ui.complex.well_moved": "[+] {filename} -> {well} kuyusuna taşındı.",
    "ui.complex.well_swapped": "[+] {filename} <-> {other} yer değiştirildi ({well}).",
    "ui.complex.well_reset": "[+] Manuel kuyu eşleştirmesi sıfırlandı.",
    "ui.complex.well_invalid": "[!] Geçersiz kuyu kodu. A01-H12 arası bir değer girin (veya 'sıfırla').",
    "ui.advanced.title": "\n--- Gelişmiş Araçlar ---",
    "ui.advanced.5": "  5  QC & Klasör Ayarları",
    "ui.advanced.8": "  8  F+R Konsensüs Birleştir (assemble)",
    "ui.advanced.9": "  9  Varyant Çağırma (variant)",
    "ui.advanced.t": "  T  Terminal Kromatogram İzle (trace)",
    "ui.advanced.p": "  P  Uçtan Uca Pipeline (16s / its / coi / cloning)",
    "ui.advanced.s": "  S  Dye-Blob / Karışık Şablon / Vektör Tarama (screen)",
    "ui.advanced.e": "  E  Otomatik Yönlü Multi-FASTA & MSA Dışa Aktar (export)",
    "ui.advanced.d": "  D  Sistem Tanı (doctor)",
    "ui.advanced.back": "  0  Ana Menüye Dön",
    "menu.trace.title": "\n--- Terminal Kromatogram İzleyici (trace) ---",
    "menu.trace.no_files": "[!] Klasörde .ab1 veya .fastq/.fq dosyası bulunamadı.",
    "menu.trace.pick_prompt": "Dosya no [1]: ",
}

EN: dict[str, str] = {
    # qc.py
    "qc.fail.len": "Length < {min_len} bp ({length} bp)",
    "qc.fail.mean_qv": "Mean QV < {min_mean_qv:.1f} ({mean_qv:.2f})",
    "qc.fail.q20_pct": "Q20% < {min_q20_pct:.1f}% ({q20_pct:.2f}%)",
    "qc.fail.crl20": "CRL20 < {min_crl20} bp ({crl20} bp)",
    "qc.report.title": "SANGER (.ab1 / .fastq) QUALITY CONTROL REPORT - ALL SAMPLES",
    "qc.report.folder": "Folder: {dir_label}",
    "qc.report.thresholds": (
        "Thresholds: Min Length={min_len} bp | Min Mean QV={min_mean_qv:.1f} | "
        "Min Q20%={min_q20_pct:.1f}% | Min CRL20={min_crl20} bp"
    ),
    "qc.report.summary": "Total: {total} | PASS: {passed_cnt} | FAIL: {failed_cnt}",
    "qc.report.col.no": "No",
    "qc.report.col.filename": "Filename",
    "qc.report.col.length": "Length",
    "qc.report.col.status": "Status",
    "qc.status.pass": "PASS",
    "qc.status.fail": "FAIL",
    "qc.file.all": "qc_report_all_samples.txt",
    "qc.file.bad": "qc_report_failed_samples.txt",
    "qc.bad.title": "FAILED SANGER SAMPLES QUALITY REPORT",
    "qc.bad.count": "Failed Samples Count: {failed_cnt} / {total}",
    "qc.bad.none": "All samples passed quality thresholds. No failed samples found.",
    "qc.bad.metrics": (
        "   Metrics -> Length: {length} bp | Mean QV: {mean_qv:.2f} | "
        "Median QV: {median_qv:.1f} | Q20%: {q20_pct:.1f}% | "
        "Q30%: {q30_pct:.1f}% | CRL20: {crl20} bp | "
        "CleanPeak%: {cpk_disp} | N: {n_count}"
    ),
    "qc.bad.reasons": "   Failure Reasons: {reasons}",
    # recall.py
    "recall.err.no_traces": "No valid DATA 9-12 chromatogram traces found in {filename}.",
    # blast_excel.py
    "blast.sheet.summary": "Summary",
    "blast.sum.col.sample": "Sample Name",
    "blast.sum.col.length": "Length (bp)",
    "blast.sum.col.mean_qv": "Mean QV",
    "blast.sum.col.q20": "Q>=20 (%)",
    "blast.sum.col.crl20": "CRL (Q20)",
    "blast.sum.col.clean_peak": "Clean Peak (%)",
    "blast.sum.col.qc_status": "QC Status",
    "blast.sum.col.top1_acc": "Top-1 NCBI Accession",
    "blast.sum.col.top1_species": "Top-1 Species",
    "blast.sum.col.top1_strain": "Top-1 Strain / Isolate",
    "blast.sum.col.top1_id": "Top-1 Identity (%)",
    "blast.sum.col.top1_cov": "Top-1 Coverage (%)",
    "blast.sum.col.top1_eval": "Top-1 E-value",
    "blast.sum.col.error": "Error",
    "blast.samp.col.rank": "Rank",
    "blast.samp.col.acc": "NCBI Accession",
    "blast.samp.col.species": "Species",
    "blast.samp.col.strain": "Strain / Isolate",
    "blast.samp.col.id": "Identity (%)",
    "blast.samp.col.cov": "Query Cover (%)",
    "blast.samp.col.eval": "E-value",
    "blast.samp.col.bitscore": "Bit Score",
    "blast.samp.col.align_len": "Alignment Length",
    "blast.samp.col.title": "Full Hit Title",
    "blast.err.label": "ERROR",
    "blast.no_match": "No match found",
    "blast.banner": (
        "Sample: {sample_name} | Length: {seq_length} bp | "
        "Mean QV: {qv_str} | Q>=20: {q20_str} | CRL20: {crl_str} | "
        "Clean Peak: {cpk_str} | Status: {qc_status_val}"
    ),
    "blast.banner_provider": " | Provider: {provider_label} ({db_label})",
    # blast_providers.py
    "blast.prov.ncbi.name": "NCBI BLAST",
    "blast.prov.ncbi.desc": "General Nucleotide / ITS / 16S",
    "blast.prov.bold.name": "BOLD Systems",
    "blast.prov.bold.desc": "Animal COI, Plant rbcL/matK, Fungal ITS DNA Barcoding",
    "blast.prov.ebi.name": "EMBL-EBI (ENA) BLAST",
    "blast.prov.ebi.desc": "General Nucleotide / Protein – INSDC",
    "blast.prov.rnacentral.name": "RNAcentral (rRNA / SILVA / RDP)",
    "blast.prov.rnacentral.desc": "16S / 18S / 28S rRNA, ITS & ncRNA (Online)",
    "blast.prov.unite.name": "UNITE (Offline)",
    "blast.prov.unite.desc": "Fungi – ITS",
    "blast.prov.silva.name": "SILVA (Offline)",
    "blast.prov.silva.desc": "Bacteria / Archaea / Eukarya – 16S / 18S / 28S rRNA",
    "blast.prov.gtdb.name": "GTDB (Genome Taxonomy Database) (Offline)",
    "blast.prov.gtdb.desc": "Bacteria & Archaea",
    "blast.prov.ezbiocloud.name": "EzBioCloud",
    "blast.prov.ezbiocloud.desc": "Bacteria & Archaea – 16S rRNA",
    "blast.custom.desc_local": "Custom Local Database",
    "blast.custom.desc_remote": "Custom Remote Database",
    "blast.menu.provider_title": "\n--- BLAST Database / Provider Selection ---",
    "blast.menu.provider_prompt": "Provider no [1]: ",
    "blast.menu.subdb_title": "\n--- {provider} Database Selection ---",
    "blast.menu.subdb_prompt": "Database no [1]: ",
    "blast.subdb.ebi.em_ncr_std_pro": "Nucleotide / rRNA | Prokaryote 16S/23S rRNA (Not protein) — High detail, Fastest",
    "blast.subdb.ebi.em_std_pro": "Nucleotide / Genome | Prokaryote Standard Sequences: Bacteria & Archaea (Not protein) — Broad coverage, Fast",
    "blast.subdb.ebi.em_ncr_std_fun": "Nucleotide / rRNA | Fungal rRNA / Non-coding RNA (Not protein) — High detail, Fastest",
    "blast.subdb.ebi.em_std_fun": "Nucleotide / Genome | Fungal Standard Sequences: Fungi (Not protein) — Broad coverage, Fast",
    "blast.subdb.ebi.em_std_pln": "Nucleotide / Genome | Plant Standard Sequences: Plants (Not protein) — Broad coverage, Fast",
    "blast.subdb.ebi.em_all": "Nucleotide / All Genomes | Full ENA Nucleotide Archive (Not protein) — Widest coverage, Slow",
    "blast.subdb.ebi.em_pro": "Nucleotide / Genome | Prokaryotes: Bacteria & Archaea (Not protein) — Broad coverage, Fast",
    "blast.subdb.ebi.em_fun": "Nucleotide / Genome | Fungi (Not protein) — Broad coverage, Fast",
    "blast.subdb.ebi.em_pln": "Nucleotide / Genome | Plants (Not protein) — Broad coverage, Fast",
    "blast.subdb.ebi.em_ncr_std": "Nucleotide / rRNA | Non-coding RNA / rRNA / tRNA (Not protein) — High detail, Fastest",
    "blast.subdb.bold.COX1": "DNA Barcode / Nucleotide | Animal COI (Cytochrome c Oxidase I, Not protein) — All records, Species-level detail, Fast",
    "blast.subdb.bold.COX1_SPECIES": "DNA Barcode / Nucleotide | Animal COI Species References (Not protein) — Curated species-level detail, Fastest",
    "blast.subdb.bold.COX1_SPECIES_PUBLIC": "DNA Barcode / Nucleotide | Animal COI Public Species Records (Not protein) — Public species-level detail, Fastest",
    "blast.subdb.bold.ITS": "DNA Barcode / Nucleotide | Fungal ITS1/ITS2 rDNA Region (Not protein) — Species-level detail, Fast",
    "blast.subdb.bold.RBCL": "DNA Barcode / Nucleotide | Plant rbcL Chloroplast Gene (Not protein) — Species-level detail, Fast",
    "blast.subdb.bold.MATK": "DNA Barcode / Nucleotide | Plant matK Chloroplast Gene (Not protein) — High species-level detail, Fast",
    "blast.subdb.rnacentral.whitelist-rrna-0": "rRNA Targeted (16S / 18S / 28S — Fast)",
    "blast.subdb.rnacentral.all": "All RNAcentral Databases (163 shards — Comprehensive, Slow)",
    "blast.summary.title": "SANGER-CLI BLAST TOP-10 SUMMARY",
    "blast.menu.saved_path": "[i] Saved database path: {path}",
    "blast.menu.db_path_prompt": "Local FASTA / BLAST DB path [{default}]: ",
    "blast.menu.db_path_req": "Local FASTA / BLAST DB path: ",
    "blast.menu.save_cfg": "Save this path to config.json? [Y/n]: ",
    "blast.menu.ez_mode_title": "\n--- EzBioCloud Connection Method ---",
    "blast.menu.ez_mode_api": "  1  Query via EzBioCloud API Key",
    "blast.menu.ez_mode_local": "  2  Query via Local 16S FASTA file",
    "blast.menu.api_key_prompt": "EzBioCloud API Key [{default}]: ",
    "blast.menu.api_key_req": "EzBioCloud API Key: ",
    "blast.menu.hits_prompt": "Max hits per sample [10]: ",
    "blast.menu.out_xlsx": "Output Excel filename [blast_results.xlsx]: ",
    "blast.menu.starting": "\n[*] Starting {provider} ({db}) for {count} sample(s) (workers: {workers})...",
    "blast.menu.querying": "  [{idx}/{total}] Querying: {name} ...",
    # settings menu
    "settings.menu.title": "\n--- Settings ---",
    "settings.menu.1": "  1  Change Language (TR / EN)",
    "settings.menu.2": "  2  Add New BLAST Database",
    "settings.menu.3": "  3  Manage Custom Databases (List / Remove)",
    "settings.menu.4": "  4  BLAST Email Address",
    "settings.menu.5": "  5  View Mode (Basic / Complex)",
    "settings.menu.back": "  0  Back to Main Menu",
    "settings.menu.invalid": "[!] Invalid choice, please enter 0-5.",
    "settings.email.current": "[i] Current: {email} ({mode})",
    "settings.email.mode_auto": "Automatic",
    "settings.email.mode_custom": "Custom",
    "settings.email.prompt": "Enter email address (press Enter or type 'auto' for automatic default): ",
    "settings.email.saved": "[+] BLAST email address saved: {email}",
    "settings.email.reset": "[+] BLAST email address reset to automatic default ({email}).",
    "settings.email.invalid": "[!] Invalid email address format (e.g. user@org.edu).",
    "settings.db.name_prompt": "Database Name (e.g. MyLab ITS): ",
    "settings.db.name_empty": "[!] Database name cannot be empty.",
    "settings.db.desc_prompt": "Description (optional, shown in parentheses): ",
    "settings.db.path_prompt": "Local Database Path (.fasta/.fa/.fna or BLAST DB, leave blank for remote API): ",
    "settings.db.url_prompt": "Remote REST API URL (optional): ",
    "settings.db.path_or_url_req": "[!] At least one of Local Database Path or REST API URL is required.",
    "settings.db.added": "[+] Custom BLAST database added: {name} (id: {db_id})",
    "settings.db.list_title": "\n--- Saved Custom BLAST Databases ---",
    "settings.db.none": "[i] No custom BLAST databases saved yet.",
    "settings.db.remove_prompt": "Database number to remove (0 / Enter to cancel): ",
    "settings.db.removed": "[+] Custom database removed: {name} (id: {db_id})",
    "settings.db.invalid_choice": "[!] Invalid database number.",
    "settings.db.path_label": "Path",
    "settings.db.url_label": "URL",
    # cli.py
    "cli.menu.1": "  1  Quality Control (QC)  — .ab1 / .fastq (folder, multi, single file)",
    "cli.menu.h": "  H  Quick QC              — Analyze entire folder with one key",
    "cli.menu.2": "  2  Base Recall           — Multi-select + interactive parameters (base_recall/)",
    "cli.menu.3": "  3  Convert Format        — .ab1 -> fasta/ | fastq/, .fasta -> fastq/",
    "cli.menu.4": "  4  BLAST                 — Top 10 species + read quality (.xlsx)",
    "cli.menu.5": "  5  QC & Folder Settings  — QC thresholds and working directory",
    "cli.menu.6": "  6  Settings              — Language and custom BLAST databases",
    "cli.menu.7": "  7  Folder Explorer (List Contents / Change Directory)",
    "menu.main.opt8": "  8  F+R Consensus Assemble  — Merge forward/reverse reads (assemble)",
    "menu.main.opt9": "  9  Variant Calling         — SNP/InDel calling vs reference FASTA (variant)",
    "menu.main.opt10": " 10  HTML/SVG Report         — 96-well plate + chromatogram report (report)",
    "cli.menu.help": "  ?  Help                  — Command-line and usage summary",
    "cli.menu.exit": "  0  Exit",
    "cli.menu.shortcuts": "  Shortcuts : ls/dir (list) | .. (parent) | cd <path> (change directory)",
    "cli.menu.prompt": "Choice: ",
    "cli.menu.bye": "Exiting. Have a great day!",
    "cli.menu.invalid": "[!] Invalid choice, please enter 0-10, H, ?, ls, .., or cd <path>.",
    "menu.assemble.title": "\n--- F+R Consensus Assembly (assemble) ---",
    "menu.assemble.mode_auto": "  1  Auto-pair and assemble all F+R reads in folder",
    "menu.assemble.mode_pair": "  2  Manually specify two files (Forward + Reverse)",
    "menu.assemble.mode_back": "  0  Return to Main Menu",
    "menu.assemble.prompt": "Choice [1]: ",
    "menu.assemble.fwd_prompt": "Forward (.ab1/.fastq/.fasta) file path: ",
    "menu.assemble.rev_prompt": "Reverse (.ab1/.fastq/.fasta) file path: ",
    "menu.assemble.overlap_prompt": "Minimum overlap (bp) [20]: ",
    "menu.assemble.identity_prompt": "Minimum identity ratio (0.0-1.0) [0.75]: ",
    "menu.assemble.out_dir_prompt": "Output folder [consensus]: ",
    "menu.assemble.no_pairs": "[i] No matching F+R read pairs found in folder.",
    "menu.assemble.done_pair": "[+] Consensus generated: {length} bp (overlap={overlap} bp, identity={identity:.1%}) -> {out_dir}",
    "menu.assemble.done_batch": "[+] Assembled {count} pair(s) -> {out_dir}",
    "menu.assemble.err": "[!] Assembly error: {err}",
    "menu.variant.title": "\n--- Variant Calling (variant) ---",
    "menu.variant.ref_prompt": "Reference FASTA file path: ",
    "menu.variant.ref_not_found": "[!] Reference FASTA not found: {path}",
    "menu.variant.sample_prompt": "Sample file paths (comma/space-separated, or Enter = all in folder): ",
    "menu.variant.sample_not_found": "[!] No valid sample files found.",
    "menu.variant.format_prompt": "Output format (tsv/vcf/xlsx/all) [all]: ",
    "menu.variant.out_dir_prompt": "Output folder [variants]: ",
    "menu.variant.done": "[+] {sample}: {count} variant(s) called (TSV/VCF/XLSX -> {out_dir})",
    "menu.variant.err": "[!] Variant calling error: {err}",
    "menu.report.title": "\n--- Interactive HTML/SVG Report (report) ---",
    "menu.report.out_prompt": "Output HTML filename [sanger_report.html]: ",
    "menu.report.max_traces_prompt": "Max embedded chromatogram traces [96]: ",
    "menu.report.done": "[+] HTML/SVG report generated: {path}",
    "menu.report.err": "[!] Report generation error: {err}",
    "cli.header.folder": "Folder",
    "cli.header.summary": "  Contents: {subdirs} folder(s) | {total_files} file(s) (.ab1: {ab1}, .fastq: {fastq}, .fasta: {fasta}, .xlsx: {xlsx}, .txt: {txt}, other: {other})",
    "cli.header.thresholds": "  QC Thresholds: Len>={min_len} bp  |  MeanQV>={min_mean_qv:.1f}  |  Q20%>={min_q20_pct:.1f}%  |  CRL20>={min_crl20} bp",
    "nav.cd.changed": "[+] Working directory changed: {path}",
    "nav.cd.not_found": "[!] Folder not found or invalid path: {raw}",
    "nav.cd.at_root": "[i] Already at root directory: {path}",
    "nav.explorer.title": "\n--- Folder Explorer (pwd: {path}) ---",
    "nav.list.pwd": "\n[Folder] {path}",
    "nav.list.subdirs_title": "  Subfolders ({count}):",
    "nav.list.no_subdirs": "  Subfolders: (none)",
    "nav.list.files_title": "  Files ({count}):",
    "nav.list.no_files": "  Files: (none)",
    "nav.list.summary": "  Summary: .ab1={ab1}, .fastq={fastq}, .fasta={fasta}, .xlsx={xlsx}, .txt={txt}, other={other}",
    "nav.list.permission_denied": "[!] Cannot read folder contents (permission denied): {path}",
    "nav.explorer.menu.1": "  1  Enter subfolder (or type d1, d2... directly)",
    "nav.explorer.menu.2": "  2  Go to parent folder (..)",
    "nav.explorer.menu.3": "  3  Go to path (~, relative path, or drag-and-drop)",
    "nav.explorer.menu.4": "  4  Go to Home folder (~)",
    "nav.explorer.menu.5": "  5  Create new folder",
    "nav.explorer.menu.6": "  6  Toggle hidden files (Current: {state})",
    "nav.explorer.menu.0": "  0  Return to Main Menu with this folder",
    "nav.state.shown": "Shown",
    "nav.state.hidden": "Hidden",
    "nav.explorer.subdir_prompt": "Subfolder number (e.g. 1 or d1, Enter to cancel): ",
    "nav.explorer.no_subdirs_to_enter": "[i] No subfolders to enter.",
    "nav.explorer.invalid_subdir": "[!] Invalid subfolder selection.",
    "nav.explorer.path_prompt": "Folder path (~, relative path, or drag-and-drop): ",
    "nav.explorer.mkdir_prompt": "New folder name (or path): ",
    "nav.explorer.mkdir_empty": "[!] Folder name cannot be empty.",
    "nav.explorer.mkdir_exists": "[!] Folder already exists: {path}",
    "nav.explorer.mkdir_created": "[+] Folder created: {path}",
    "nav.explorer.mkdir_enter_prompt": "Enter the newly created folder? [Y/n]: ",
    "nav.explorer.mkdir_error": "[!] Failed to create folder ({err}): {path}",
    "nav.explorer.hidden_toggled": "[i] Hidden files: {state}",
    "nav.explorer.invalid": "[!] Invalid choice. Enter 0-6, d<N>, .., ~, or cd <path>.",
    "nav.explorer.perm_error": "[!] Permission denied for folder: {path}",
    "cli.lang.changed": "[+] Language updated: {lang}",
    "cli.err.invalid_dir": "[!] Not a valid directory: {work_dir}",
    "cli.err.no_blast_files": "[!] No .ab1, .fastq, or .fasta files found in directory.",
    "cli.msg.reports": "\n[+] Reports: {r0} | {r1}",
    "cli.msg.converted": "[+] Converted {count} file(s) -> {dest}",
    "cli.arg.lang_help": "UI and output language (tr or en)",
    "cli.parser.desc": "Sanger (.ab1 / .fastq) quality control, base recall, format conversion, and NCBI BLAST tool",
    "cli.parser.dir_help": "Working directory (default: current directory)",
    "cli.parser.qc_help": "Run QC analysis for all .ab1/.fastq files in directory",
    "cli.parser.qc_files_help": "Run QC analysis for specified .ab1/.fastq files",
    "cli.parser.convert_help": "Batch format conversion",
    "cli.parser.min_q_help": "Minimum Phred score for ab1_to_fasta",
    "cli.parser.default_q_help": "Fixed Phred score for fasta_to_fastq",
    "cli.parser.blast_help": "Run BLAST for samples in directory and export Excel",
    "cli.parser.provider_help": "BLAST provider",
    "cli.parser.db_help": "BLAST database",
    "cli.parser.db_path_help": "Local FASTA or BLAST DB path (unite/silva/gtdb/ezbiocloud or custom DB)",
    "cli.parser.api_key_help": "API key (e.g. EzBioCloud)",
    "cli.parser.workers_help": "Number of parallel query workers (default: auto by CPU)",
    "cli.parser.hits_help": "Maximum BLAST hits per sample",
    "cli.parser.out_xlsx_help": "BLAST Excel output filename",
    "cli.epilog": (
        "Subcommands:\n"
        "  qc        Quality control analysis (.ab1 / .fastq) and report generation\n"
        "  recall    Trace-based base re-calling (base_recall/ outputs)\n"
        "  convert   Batch or single format conversion (ab12fasta, ab12fastq, fasta2fastq)\n"
        "  blast     NCBI BLAST query and Top-10 Excel (.xlsx) report\n\n"
        "Interactive Mode:\n"
        "  sanger-cli                     Open interactive menu in current directory\n"
        "  sanger-cli /data/folder        Open interactive menu in specified directory\n\n"
        "Examples:\n"
        "  sanger-cli qc -d ./samples --min-qv 25\n"
        "  sanger-cli qc sample1.ab1 sample2.fastq --no-txt\n"
        "  sanger-cli recall bad.ab1 --mode full_trace --curv-weight 2.0\n"
        "  sanger-cli convert ab12fasta -d ./samples --min-q 20\n"
        "  sanger-cli blast -d ./samples --db its_refseq_fungi --hits 10 -o result.xlsx\n\n"
        "For subcommand details:\n"
        "  sanger-cli <command> --help   (e.g., sanger-cli qc --help)\n"
    ),
    # interactive menus: qc, recall, convert
    "menu.invalid_choice": "[!] Invalid choice.",
    "menu.qc.title": "\n--- Quality Analysis (QC) ---",
    "menu.qc.opt1": "  1  Full Folder     — Analyze all .ab1 and .fastq/.fq files",
    "menu.qc.opt2": "  2  Multi-Select    — Pick from folder (1,3,5 | 1-4 | all)",
    "menu.qc.opt3": "  3  Single File     — Enter path or pick from list",
    "menu.qc.back": "  0  Back",
    "menu.qc.choice": "Choice [1]: ",
    "menu.qc.no_files": "\n[!] No .ab1 or .fastq/.fq files found in folder.",
    "menu.qc.files_title": "\n--- Files in Folder ---",
    "menu.qc.multi_prompt": "Selection ('1,3,5' | '1-4' | 'all'): ",
    "menu.qc.none_selected": "[!] No files selected.",
    "menu.qc.selected_report_file": "qc_selected_summary.txt",
    "menu.qc.single_report_file": "{stem}_qc_summary.txt",
    "menu.qc.path_prompt": "Enter file path (leave blank to pick from folder): ",
    "menu.qc.file_not_found": "[!] File not found: {path}",
    "menu.qc.unsupported_ext": "[!] Unsupported extension: {ext} (supported: .ab1, .fastq, .fq)",
    "menu.qc.single_title": "\n--- Single File Selection ---",
    "menu.qc.file_num_prompt": "File number: ",
    "menu.qc.invalid_file_num": "[!] Invalid file number.",
    "menu.recall.no_ab1": "\n[!] No original .ab1 files found in folder.",
    "menu.recall.examples": "\nSelection examples: '1,3,5' | '1-4' | 'all' | 'bad'",
    "menu.recall.prompt": "Sample(s) for recall: ",
    "menu.recall.none_selected": "[!] No samples selected.",
    "menu.recall.selected": "\n[*] Selected samples ({count}): {names}",
    "menu.recall.report_title": "SANGER-CLI BASE RECALL SUMMARY",
    "menu.recall.report_folder": "Folder: {work_dir}",
    "menu.recall.report_params": "Mode: {start_mode} | CurvWeight: {curv_weight} | MinAmp: {min_amp}",
    "menu.recall.starting": "\n[*] Starting Base Recall for {count} sample(s) (mode: {mode})...",
    "menu.recall.result_line": "  [+] {filename}: {orig_len} bp -> {rec_len} bp (+{rescued_len} bases, spacing={spacing})",
    "menu.recall.err_line": "  [!] {filename} error: {err}",
    "menu.recall.report_file": "base_recall_summary.txt",
    "menu.convert.title": "\n--- Format Conversion ---",
    "menu.convert.out_dirs": "Output folders: {fasta_dir} | {fastq_dir}",
    "menu.convert.opt1": "  1  .ab1   -> fasta/   (optional quality trimming)",
    "menu.convert.opt2": "  2  .ab1   -> fastq/   (real PCON Phred+33)",
    "menu.convert.opt3": "  3  .fasta -> fastq/   (fixed Phred+33)",
    "menu.convert.back": "  0  Back",
    "menu.convert.choice": "Choice: ",
    "menu.convert.report_title": "SANGER-CLI FORMAT CONVERSION SUMMARY",
    "menu.convert.report_folder": "Folder: {work_dir}",
    "menu.convert.no_ab1": "[!] No .ab1 files in folder.",
    "menu.convert.ab1_prompt": "Selection ('all' or numbers/range e.g. 1,2): ",
    "menu.convert.min_q_prompt": "Minimum quality trim threshold (min_q, 0 = no trim) [0]: ",
    "menu.convert.summary_ab1_fasta": "Conversion: .ab1 -> fasta/ (min_q={min_q})",
    "menu.convert.summary_ab1_fastq": "Conversion: .ab1 -> fastq/ (real PCON Phred+33)",
    "menu.convert.no_fasta": "[!] No .fasta/.fas/.fa/.fna files in folder (or fasta/ subfolder).",
    "menu.convert.fasta_prompt": "Selection ('all' or numbers/range): ",
    "menu.convert.default_q_prompt": "Default Phred quality score (default_q) [40]: ",
    "menu.convert.summary_fasta_fastq": "Conversion: .fasta -> fastq/ (default_q={default_q})",
    "menu.convert.report_file": "format_conversion_summary.txt",
    # updater.py & update subcommand
    "update.checking": "[*] Current version: {current} — checking for updates...",
    "update.check_failed": "[!] Could not fetch update information (network error or no release found).",
    "update.available": "[+] New version available: {latest} (current: {current}). Run 'sanger-cli update' to upgrade.",
    "update.up_to_date": "[+] sanger-cli is already up to date (version {current}).",
    "update.installing_source": "[*] Updating from custom source: {source}",
    "update.installing_target": "[*] Updating package from: {target}",
    "update.git_failed": "[!] Failed to check git repository status.",
    "update.git_dirty": "[!] Working tree has uncommitted changes ({repo}). Aborting to avoid overwriting; pass --force to override.",
    "update.git_pulling": "[*] Pulling latest changes from origin/main: {repo}",
    "update.git_pull_failed": "[!] 'git pull --ff-only origin main' failed.",
    "update.failed": "[!] Update failed (exit code: {code}).",
    "update.verified": "[+] Update completed and verified: {version}",
    "update.cli.help": "Update sanger-cli to the latest version",
    "update.cli.desc": "Update sanger-cli in the active Python environment without touching user config or cache.",
    "update.cli.check_help": "Check for updates without installing",
    "update.cli.force_help": "Force reinstall even if up to date, or proceed on dirty git tree",
    "update.cli.pure_python_help": "Set SANGER_CLI_PURE_PYTHON=1 during build (pure Python mode)",
    "update.cli.source_help": "Custom pip install source (URL or local path/wheel)",
    # Dual-mode UI (Basic / Complex) & Settings
    "cli.arg.ui_help": "UI view mode (basic or complex; default: basic)",
    "settings.ui.title": "\n--- View Mode ---",
    "settings.ui.current": "[i] Current view: {mode}",
    "settings.ui.opt1": "  1  Basic View   (Minimal, beginner-friendly + live sequence)",
    "settings.ui.opt2": "  2  Complex View (KPI cards, 4-channel chromatogram, 96-well plate)",
    "settings.ui.prompt": "Choice [1/2, Enter to cancel]: ",
    "settings.ui.invalid": "[!] Invalid choice. Please enter 1 (Basic) or 2 (Complex).",
    "settings.ui.changed": "[+] View mode updated: {mode}",
    "settings.ui.mode.basic": "Basic",
    "settings.ui.mode.complex": "Complex",
    "ui.quality.high": "High",
    "ui.quality.medium": "Medium",
    "ui.quality.low": "Low",
    "ui.quality.high_l": "high",
    "ui.quality.medium_l": "medium",
    "ui.quality.low_l": "low",
    "ui.hint.short_noisy": "short/noisy",
    "ui.hint.short": "short read",
    "ui.hint.noisy": "noisy",
    "ui.hint.mixed": "mixed peak",
    "ui.qc.empty": "[!] No .ab1 or .fastq/.fq files found to analyze.",
    "ui.summary.good": "{count} good",
    "ui.summary.warn": "{count} medium",
    "ui.summary.bad": "{count} low",
    "ui.basic.folder_label": "Folder ",
    "ui.basic.content_label": "Files  ",
    "ui.basic.content_summary": "{total} files (.ab1: {ab1}, .fastq: {fastq}, .fasta: {fasta})",
    "ui.basic.prompt_heading": "WHAT WOULD YOU LIKE TO DO?",
    "ui.basic.m1": "Quality Check (QC)       — Check if reads are good or low (H: Quick)",
    "ui.basic.m2": "Rescue Low Quality       — Re-call bases on noisy or short reads",
    "ui.basic.m3": "Convert Format           — .ab1 -> FASTA / FASTQ",
    "ui.basic.m4": "Species ID (BLAST)       — Identify species and export Excel",
    "ui.basic.m10": "Visual HTML Report       — Generate browser summary report",
    "ui.basic.m6": "Settings                 — Language, View (Basic/Complex), BLAST DB",
    "ui.basic.m7": "Folder Explorer (List Contents / Change Directory)",
    "ui.basic.mg": "Advanced tools           (5: Thresholds · 8: F+R · 9: Variant · T: Trace · P: Pipeline)",
    "ui.basic.mv": "Switch to Complex view",
    "ui.basic.mhelp": "Help",
    "ui.basic.m0": "Exit",
    "ui.basic.qc_breadcrumb": "sanger-cli > Quality Control  (Basic View)",
    "ui.basic.col_sample": "Sample",
    "ui.basic.col_len": "Length",
    "ui.basic.col_quality": "Quality",
    "ui.basic.col_status": "Status",
    "ui.basic.unit_base": "bp",
    "ui.basic.summary_label": "Summary",
    "ui.basic.seq_header": "Selected Read: {filename}  ({start}-{end} bp)",
    "ui.basic.no_trace": "Sequence preview unavailable for selected sample.",
    "ui.basic.recall_cta": "{count} low-quality sample(s) found. Would you like to rescue them? ([r])",
    "ui.basic.qc_keys": "[↑/↓] Select   [←/→] Pan   [r] Rescue   [d] Complex view   [s] Save   [Enter] Continue",
    "ui.complex.grp1": "1. QUALITY & REVIEW",
    "ui.complex.grp2": "2. SEQUENCE PROCESSING",
    "ui.complex.grp3": "3. IDENTIFICATION & REPORT",
    "ui.complex.grp4": "4. WORKSPACE",
    "ui.complex.m1": "Quality Control (QC)     — .ab1 / .fastq (folder, multi, single file)",
    "ui.complex.mh": "Quick QC                 — Analyze entire folder with one key",
    "ui.complex.m2": "Base Recall              — Trace-based base re-calling",
    "ui.complex.mt": "View Chromatogram (trace)— 4-channel terminal sequence & quality view",
    "ui.complex.m3": "Convert Format           — .ab1 -> fasta/ | fastq/, .fasta -> fastq/",
    "ui.complex.m8": "F+R Consensus Assemble   — Merge forward/reverse reads (assemble)",
    "ui.complex.m9": "Variant Calling          — SNP/InDel/CDS vs reference FASTA (variant)",
    "ui.complex.m4": "BLAST                    — Top 10 species + read quality (.xlsx)",
    "ui.complex.m10": "HTML/SVG Report          — 96-well plate + chromatogram report (report)",
    "ui.complex.m5": "QC & Folder Settings     — QC thresholds and working directory",
    "ui.complex.m6": "Settings                 — Language, View Mode & custom BLAST DBs",
    "ui.complex.m7": "Folder Explorer (List Contents / Change Directory)",
    "ui.complex.mg": "Advanced Tools           — Pipeline, Screen, Deconvolve, Export, Doctor",
    "ui.complex.mv": "Switch to Basic view",
    "ui.complex.mhelp": "Help                     — Command-line and usage summary",
    "ui.complex.m0": "Exit",
    "ui.complex.kpi_total": "TOTAL SAMPLES",
    "ui.complex.kpi_files": "Files",
    "ui.complex.kpi_pass": "PASS",
    "ui.complex.kpi_fail": "FAIL",
    "ui.complex.kpi_recall_hint": "Recall Suggested",
    "ui.complex.kpi_qv_crl": "AVG QV / CRL20",
    "ui.complex.col_well": "Well",
    "ui.complex.col_file": "Filename",
    "ui.complex.col_len": "Len",
    "ui.complex.col_qv": "MeanQV",
    "ui.complex.col_q20": "Q20%",
    "ui.complex.col_crl": "CRL20",
    "ui.complex.col_cpk": "CleanPk",
    "ui.complex.col_status": "Status",
    "ui.complex.chrom_title": "Chromatogram: {filename} ({start}-{end} bp)",
    "ui.complex.chrom_empty": "Chromatogram",
    "ui.complex.plate_title": "96-Well Plate Summary",
    "ui.complex.plate_selected": "Selected: {well}",
    "ui.complex.detail_title": "Selected Sample: {well}",
    "ui.complex.detail_file": "File",
    "ui.complex.detail_len": "Length",
    "ui.complex.detail_qv": "Mean QV",
    "ui.complex.detail_q20": "Q20%",
    "ui.complex.detail_crl": "CRL20",
    "ui.complex.detail_cpk": "CleanPk",
    "ui.complex.detail_hint": "Note",
    "ui.complex.detail_ok": "Clean read (pass)",
    "ui.trace.row_base": "Base",
    "ui.trace.row_sig": "Peak",
    "ui.trace.row_qv": "QV",
    "ui.trace.row_het": "Het",
    "ui.complex.qc_keys": "[↑/↓] Move   [←/→] Pan   [w] Move Well   [r] Recall Failed   [d] Basic view   [s] Save   [Enter] Continue",
    "ui.complex.well_prompt": "New well ({filename}, current {well}) [A01-H12, reset, Enter=cancel]: ",
    "ui.complex.well_moved": "[+] Moved {filename} -> well {well}.",
    "ui.complex.well_swapped": "[+] Swapped {filename} <-> {other} ({well}).",
    "ui.complex.well_reset": "[+] Manual well mapping reset.",
    "ui.complex.well_invalid": "[!] Invalid well ID. Enter A01-H12 (or 'reset').",
    "ui.advanced.title": "\n--- Advanced Tools ---",
    "ui.advanced.5": "  5  QC & Folder Settings",
    "ui.advanced.8": "  8  F+R Consensus Assemble (assemble)",
    "ui.advanced.9": "  9  Variant Calling (variant)",
    "ui.advanced.t": "  T  Terminal Chromatogram View (trace)",
    "ui.advanced.p": "  P  End-to-End Pipeline (16s / its / coi / cloning)",
    "ui.advanced.s": "  S  Dye-Blob / Mixed Template / Vector Screen (screen)",
    "ui.advanced.e": "  E  Auto-Oriented Multi-FASTA & MSA Export (export)",
    "ui.advanced.d": "  D  System Diagnostics (doctor)",
    "ui.advanced.back": "  0  Back to Main Menu",
    "menu.trace.title": "\n--- Terminal Chromatogram Viewer (trace) ---",
    "menu.trace.no_files": "[!] No .ab1 or .fastq/.fq files found in folder.",
    "menu.trace.pick_prompt": "File number [1]: ",
}


def t(key: str, **kwargs: Any) -> str:
    """Translate a message key into the active language."""
    lang = get_lang()
    table = EN if lang == "en" else TR
    template = table.get(key) or TR.get(key) or key
    if kwargs:
        return template.format(**kwargs)
    return template
