# =============================================================================
#  GENETİK ALGORİTMA İLE BASINÇLI KAP TASARIMI OPTİMİZASYONU
#  Tkinter Tabanlı İnteraktif Arayüz
# =============================================================================
#
#  Problem: Silindirik bir basınçlı kabın MİNİMUM MALİYETLİ boyutlarını
#           bulmak. (Klasik mühendislik benchmark - Kannan & Kramer, 1994)
#
#  Tasarım Değişkenleri (4 adet):
#     Ts : Silindirik kabuğun kalınlığı           (inç)
#     Th : Yarı küresel uç kapakların kalınlığı   (inç)
#     R  : Kabın iç yarıçapı                       (inç)
#     L  : Silindirik kısmın uzunluğu             (inç)
#
#  Maliyet Fonksiyonu (USD):
#     f(x) = 0.6224*Ts*R*L + 1.7781*Th*R^2 + 3.1661*Ts^2*L + 19.84*Ts^2*R
#
#  Kısıtlar (ASME):
#     g1: -Ts + 0.0193*R    <= 0
#     g2: -Th + 0.00954*R   <= 0
#     g3: -π*R²*L - (4/3)*π*R³ + 1296000  <= 0
#     g4:  L - 240          <= 0
#
#  Bilinen en iyi (literatür):  f* ≈ 6059.7143 USD
#
#  Kullanım: python basincli_kap_GA_UI.py

# 01101100100110|11010110010011|01100100110110|10110100100110
#   → Ts=2.5  → Th=1.8        → R=67          → L=145
# =============================================================================

import tkinter as tk
from tkinter import ttk, messagebox
import numpy as np
import matplotlib
matplotlib.use("TkAgg")
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg


# =============================================================================
#  GA - PROBLEM TANIMI
# =============================================================================

def maliyet_fonksiyonu(Ts, Th, R, L):
    return (0.6224 * Ts * R * L
            + 1.7781 * Th * R**2
            + 3.1661 * Ts**2 * L
            + 19.84  * Ts**2 * R)


def kisitlari_hesapla(Ts, Th, R, L):
    g1 = -Ts + 0.0193 * R
    g2 = -Th + 0.00954 * R
    g3 = -np.pi * R**2 * L - (4.0/3.0) * np.pi * R**3 + 1296000.0
    g4 =  L - 240.0
    return g1, g2, g3, g4


# =============================================================================
#  GA - OPERATÖRLER
# =============================================================================

def kromozom_decode(kromozom, alt, ust, bit_degisken):
    x = np.zeros(4)
    bas = 0
    for i in range(4):
        son = bas + bit_degisken[i]
        bit_dizisi = kromozom[bas:son]
        ondalik = int("".join(map(str, bit_dizisi)), 2)
        max_int = (1 << bit_degisken[i]) - 1
        x[i] = alt[i] + ondalik * (ust[i] - alt[i]) / max_int
        bas = son
    return x


def populasyon_degerlendir(populasyon, alt, ust, bit_degisken, ceza):
    n = populasyon.shape[0]
    maliyetler = np.zeros(n)
    tasarimlar = np.zeros((n, 4))
    ihlaller   = np.zeros(n)
    for k in range(n):
        x = kromozom_decode(populasyon[k], alt, ust, bit_degisken)
        tasarimlar[k] = x
        Ts, Th, R, L = x
        f = maliyet_fonksiyonu(Ts, Th, R, L)
        g1, g2, g3, g4 = kisitlari_hesapla(Ts, Th, R, L)
        ihlaller[k] = max(0, g1, g2, g3, g4)
        toplam_ihlal = (max(0, g1)**2 + max(0, g2)**2
                        + max(0, g3)**2 + max(0, g4)**2)
        maliyetler[k] = f + ceza * toplam_ihlal
    return maliyetler, tasarimlar, ihlaller


def turnuva_sec(populasyon, uygunluk, k, rng):
    n = populasyon.shape[0]
    adaylar = rng.choice(n, size=k, replace=False)
    en_iyi = adaylar[np.argmax(uygunluk[adaylar])]
    return populasyon[en_iyi].copy()


def tek_noktali_caprazla(p1, p2, rng):
    L = len(p1)
    nokta = rng.integers(1, L)
    c1 = np.concatenate([p1[:nokta], p2[nokta:]])
    c2 = np.concatenate([p2[:nokta], p1[nokta:]])
    return c1, c2


def bit_flip_mutasyon(birey, oran, rng):
    maske = rng.random(len(birey)) < oran
    birey = birey.copy()
    birey[maske] = 1 - birey[maske]
    return birey


# =============================================================================
#  KULLANICI ARAYÜZÜ
# =============================================================================

class GA_UI:
    def __init__(self, root):
        self.root = root
        self.root.title("Basınçlı Kap Tasarımı - Genetik Algoritma")
        self.root.geometry("1280x780")
        self.root.configure(bg="#f0f0f0")

        # GA durumu
        self.calisiyor   = False
        self.dur_istegi  = False

        # ---- ANA DÜZEN: SOL (PARAMETRELER) | SAĞ (GRAFİK + SONUÇ) ----
        ana_cerceve = tk.Frame(root, bg="#f0f0f0")
        ana_cerceve.pack(fill="both", expand=True, padx=10, pady=10)

        sol = tk.Frame(ana_cerceve, bg="#f0f0f0", width=380)
        sol.pack(side="left", fill="y", padx=(0, 10))
        sol.pack_propagate(False)

        sag = tk.Frame(ana_cerceve, bg="#f0f0f0")
        sag.pack(side="right", fill="both", expand=True)

        self._sol_paneli_olustur(sol)
        self._sag_paneli_olustur(sag)

    # ----------------------------------------------------------
    #   SOL PANEL  — Parametre girişleri ve butonlar
    # ----------------------------------------------------------
    def _sol_paneli_olustur(self, sol):

        # Başlık
        baslik = tk.Label(sol, text="GENETİK ALGORİTMA",
                          font=("Calibri", 16, "bold"),
                          bg="#2C5F2D", fg="white", pady=10)
        baslik.pack(fill="x")

        alt_baslik = tk.Label(sol, text="Basınçlı Kap Tasarımı Optimizasyonu \n"
                                        "f(x) = 0.6224·Ts·R·L + 1.7781·Th·R² + 3.1661·Ts²·L + 19.84·Ts²·R",
                              font=("Calibri", 11, "italic"),
                              bg="#97BC62", fg="#1A3D1B", pady=5)
        alt_baslik.pack(fill="x", pady=(0, 10))

        # ===== GA Parametreleri =====
        ga_grup = tk.LabelFrame(sol, text=" GA Parametreleri ",
                                font=("Calibri", 11, "bold"),
                                bg="#f0f0f0", fg="#2C5F2D",
                                padx=10, pady=8)
        ga_grup.pack(fill="x", pady=5)

        # Parametre girişleri için yardımcı: (etiket, değişken_adı, varsayılan)
        self.parametre_giris = {}
        ga_parametreler = [
            ("Popülasyon Boyutu",     "pop_boyut",        "100"),
            ("Jenerasyon Sayısı",     "iterasyon",        "250"),
            ("Turnuva Boyutu (k)",    "turnuva_boyutu",   "4"),
            ("Çaprazlama Oranı",      "caprazlama_orani", "0.85"),
            ("Mutasyon Oranı",        "mutasyon_orani",   "0.04"),
            ("Elitizm (en iyi birey)", "elitizm",          "2"),
            ("Ceza Katsayısı",        "ceza_katsayisi",   "1e8"),
            ("Bit / Değişken",        "bit_degisken",     "14"),
        ]
        for i, (etiket, ad, varsayilan) in enumerate(ga_parametreler):
            tk.Label(ga_grup, text=etiket + ":",
                     font=("Calibri", 10),
                     bg="#f0f0f0", anchor="w").grid(
                row=i, column=0, sticky="w", pady=3, padx=(0, 5))
            entry = tk.Entry(ga_grup, font=("Consolas", 10), width=12,
                             relief="solid", bd=1)
            entry.insert(0, varsayilan)
            entry.grid(row=i, column=1, sticky="ew", pady=3)
            self.parametre_giris[ad] = entry
        ga_grup.grid_columnconfigure(1, weight=1)

        # ===== Değişken Sınırları =====
        sinir_grup = tk.LabelFrame(sol, text=" Tasarım Değişkeni Sınırları ",
                                    font=("Calibri", 11, "bold"),
                                    bg="#f0f0f0", fg="#2C5F2D",
                                    padx=10, pady=8)
        sinir_grup.pack(fill="x", pady=5)

        tk.Label(sinir_grup, text="Değişken", font=("Calibri", 10, "bold"),
                 bg="#f0f0f0").grid(row=0, column=0, padx=2)
        tk.Label(sinir_grup, text="Min", font=("Calibri", 10, "bold"),
                 bg="#f0f0f0").grid(row=0, column=1, padx=2)
        tk.Label(sinir_grup, text="Max", font=("Calibri", 10, "bold"),
                 bg="#f0f0f0").grid(row=0, column=2, padx=2)
        tk.Label(sinir_grup, text="Birim", font=("Calibri", 10, "bold"),
                 bg="#f0f0f0").grid(row=0, column=3, padx=2)

        self.sinir_girisi = {}
        degiskenler = [
            ("Ts (Kabuk kal.)",  "0.1",   "10",   "inç"),
            ("Th (Kapak kal.)",  "0.1",   "10",   "inç"),
            ("R  (İç yarıçap)",  "25",    "100",  "inç"),
            ("L  (Uzunluk)",     "25",    "200",  "inç"),
        ]
        for i, (etiket, mn, mx, br) in enumerate(degiskenler):
            tk.Label(sinir_grup, text=etiket, font=("Consolas", 9),
                     bg="#f0f0f0", anchor="w").grid(
                row=i+1, column=0, sticky="w", padx=2, pady=2)
            e_min = tk.Entry(sinir_grup, font=("Consolas", 9), width=7,
                             relief="solid", bd=1)
            e_min.insert(0, mn)
            e_min.grid(row=i+1, column=1, padx=2, pady=2)
            e_max = tk.Entry(sinir_grup, font=("Consolas", 9), width=7,
                             relief="solid", bd=1)
            e_max.insert(0, mx)
            e_max.grid(row=i+1, column=2, padx=2, pady=2)
            tk.Label(sinir_grup, text=br, font=("Calibri", 9),
                     bg="#f0f0f0").grid(row=i+1, column=3, padx=2)
            self.sinir_girisi[i] = (e_min, e_max)

        # ===== Butonlar =====
        btn_grup = tk.Frame(sol, bg="#f0f0f0")
        btn_grup.pack(fill="x", pady=10)

        self.btn_calistir = tk.Button(btn_grup, text="▶  Çalıştır",
                                      font=("Calibri", 11, "bold"),
                                      bg="#2C5F2D", fg="white",
                                      activebackground="#1A3D1B",
                                      activeforeground="white",
                                      relief="flat", pady=8,
                                      command=self.calistir)
        self.btn_calistir.pack(side="left", fill="x", expand=True, padx=(0, 3))

        self.btn_durdur = tk.Button(btn_grup, text="⏹  Durdur",
                                    font=("Calibri", 11, "bold"),
                                    bg="#B85042", fg="white",
                                    activebackground="#7d3329",
                                    activeforeground="white",
                                    relief="flat", pady=8,
                                    state="disabled",
                                    command=self.durdur)
        self.btn_durdur.pack(side="left", fill="x", expand=True, padx=(3, 3))

        self.btn_sifirla = tk.Button(btn_grup, text="↺  Sıfırla",
                                     font=("Calibri", 11, "bold"),
                                     bg="#5C6B5D", fg="white",
                                     activebackground="#3d4a3e",
                                     activeforeground="white",
                                     relief="flat", pady=8,
                                     command=self.sifirla)
        self.btn_sifirla.pack(side="left", fill="x", expand=True, padx=(3, 0))

        # ===== Durum Çubuğu =====
        self.durum_label = tk.Label(sol, text="Hazır",
                                     font=("Calibri", 10, "italic"),
                                     bg="#f0f0f0", fg="#5C6B5D",
                                     anchor="w")
        self.durum_label.pack(fill="x", pady=(5, 0))

        self.ilerleme = ttk.Progressbar(sol, mode="determinate",
                                         length=350, maximum=100)
        self.ilerleme.pack(fill="x", pady=5)

    # ----------------------------------------------------------
    #   SAĞ PANEL  — Grafik + Sonuç
    # ----------------------------------------------------------
    def _sag_paneli_olustur(self, sag):
        # ===== Üst: Grafik =====
        grafik_cerceve = tk.LabelFrame(sag, text=" Yakınsama Eğrisi ",
                                        font=("Calibri", 11, "bold"),
                                        bg="#f0f0f0", fg="#2C5F2D")
        grafik_cerceve.pack(fill="both", expand=True)

        self.fig = Figure(figsize=(7.5, 4.5), dpi=100, facecolor="white")
        self.ax = self.fig.add_subplot(111)
        self._grafigi_temizle()

        self.canvas = FigureCanvasTkAgg(self.fig, master=grafik_cerceve)
        self.canvas.draw()
        self.canvas.get_tk_widget().pack(fill="both", expand=True,
                                          padx=5, pady=5)

        # ===== Alt: Sonuç =====
        sonuc_cerceve = tk.LabelFrame(sag, text=" Optimum Tasarım Sonucu ",
                                       font=("Calibri", 11, "bold"),
                                       bg="#f0f0f0", fg="#2C5F2D")
        sonuc_cerceve.pack(fill="x", pady=(10, 0))

        # Sol: Maliyet
        sol_sonuc = tk.Frame(sonuc_cerceve, bg="#f0f0f0")
        sol_sonuc.pack(side="left", padx=15, pady=10, fill="y")

        tk.Label(sol_sonuc, text="MİNİMUM MALİYET",
                 font=("Calibri", 9, "bold"), bg="#f0f0f0",
                 fg="#5C6B5D").pack(anchor="w")
        self.lbl_maliyet = tk.Label(sol_sonuc, text="--- USD",
                                     font=("Calibri", 24, "bold"),
                                     bg="#f0f0f0", fg="#2C5F2D")
        self.lbl_maliyet.pack(anchor="w")
        self.lbl_nesil = tk.Label(sol_sonuc, text="Bulunduğu nesil: -",
                                   font=("Calibri", 9, "italic"),
                                   bg="#f0f0f0", fg="#5C6B5D")
        self.lbl_nesil.pack(anchor="w")

        # Ayraç
        ttk.Separator(sonuc_cerceve, orient="vertical").pack(
            side="left", fill="y", padx=10, pady=10)

        # Orta: 4 değişken
        orta_sonuc = tk.Frame(sonuc_cerceve, bg="#f0f0f0")
        orta_sonuc.pack(side="left", padx=10, pady=10, fill="y")

        tk.Label(orta_sonuc, text="OPTİMUM DEĞİŞKENLER",
                 font=("Calibri", 9, "bold"), bg="#f0f0f0",
                 fg="#5C6B5D").grid(row=0, column=0, columnspan=2,
                                    sticky="w")

        self.lbl_degiskenler = {}
        for i, sym in enumerate(["Ts", "Th", "R", "L"]):
            r = (i // 2) + 1
            c = (i % 2) * 2
            tk.Label(orta_sonuc, text=f"{sym}:",
                     font=("Calibri", 11, "bold"),
                     bg="#f0f0f0", fg="#B85042").grid(
                row=r, column=c, sticky="w", padx=(0, 5), pady=2)
            lbl = tk.Label(orta_sonuc, text="-",
                           font=("Consolas", 11), bg="#f0f0f0",
                           fg="#1A3D1B", width=12, anchor="w")
            lbl.grid(row=r, column=c+1, sticky="w", padx=(0, 15), pady=2)
            self.lbl_degiskenler[sym] = lbl

        # Ayraç
        ttk.Separator(sonuc_cerceve, orient="vertical").pack(
            side="left", fill="y", padx=10, pady=10)

        # Sağ: Kısıt durumu + Literatür
        sag_sonuc = tk.Frame(sonuc_cerceve, bg="#f0f0f0")
        sag_sonuc.pack(side="left", padx=10, pady=10, fill="y")

        tk.Label(sag_sonuc, text="KISIT DURUMU",
                 font=("Calibri", 9, "bold"), bg="#f0f0f0",
                 fg="#5C6B5D").grid(row=0, column=0, columnspan=2, sticky="w")
        self.lbl_kisit = {}
        for i, sym in enumerate(["g1", "g2", "g3", "g4"]):
            r = (i // 2) + 1
            c = (i % 2) * 2
            tk.Label(sag_sonuc, text=f"{sym}:",
                     font=("Calibri", 10, "bold"), bg="#f0f0f0").grid(
                row=r, column=c, sticky="w", padx=(0, 3), pady=2)
            lbl = tk.Label(sag_sonuc, text="-",
                           font=("Consolas", 10), bg="#f0f0f0",
                           width=10, anchor="w")
            lbl.grid(row=r, column=c+1, sticky="w", padx=(0, 10), pady=2)
            self.lbl_kisit[sym] = lbl

        tk.Label(sag_sonuc, text="Literatür: 6059.71 USD",
                 font=("Calibri", 9, "italic"), bg="#f0f0f0",
                 fg="#5C6B5D").grid(row=3, column=0, columnspan=4,
                                    sticky="w", pady=(5, 0))
        self.lbl_hata = tk.Label(sag_sonuc, text="Hata: -",
                                  font=("Calibri", 10, "bold"),
                                  bg="#f0f0f0", fg="#B85042")
        self.lbl_hata.grid(row=4, column=0, columnspan=4, sticky="w")

    # ----------------------------------------------------------
    #   GRAFIK YARDIMCILARI
    # ----------------------------------------------------------
    def _grafigi_temizle(self):
        self.ax.clear()
        self.ax.set_xlabel("Jenerasyon (Nesil)", fontsize=11)
        self.ax.set_ylabel("Maliyet (USD)", fontsize=11)
        self.ax.set_title("Yakınsama Eğrisi", fontsize=12, fontweight="bold")
        self.ax.grid(True, alpha=0.3)
        self.ax.text(0.5, 0.5, "Çalıştırmak için 'Çalıştır' butonuna basın",
                     transform=self.ax.transAxes, ha="center", va="center",
                     fontsize=11, color="#5C6B5D", style="italic")
        self.fig.tight_layout()

    def _grafigi_guncelle(self, min_maliyet, ort_maliyet, nesil):
        self.ax.clear()
        nesiller = np.arange(1, nesil + 1)
        self.ax.plot(nesiller, min_maliyet[:nesil], "r-", linewidth=2.2,
                     label="En İyi Maliyet")
        # Ortalama: aşırı değerleri kırp
        ort_temiz = ort_maliyet[:nesil].copy()
        ort_temiz[ort_temiz > 1e5] = np.nan
        self.ax.plot(nesiller, ort_temiz, "b--", linewidth=1.3,
                     alpha=0.7, label="Ortalama Maliyet")
        self.ax.axhline(6059.7143, color="g", linestyle=":", linewidth=1.8,
                        label="Literatür (6059.7 USD)")
        self.ax.set_xlabel("Jenerasyon (Nesil)", fontsize=11)
        self.ax.set_ylabel("Maliyet (USD) — log ölçek", fontsize=11)
        self.ax.set_title("Yakınsama Eğrisi", fontsize=12, fontweight="bold")
        self.ax.set_yscale("log")
        self.ax.grid(True, alpha=0.3, which="both")
        self.ax.legend(loc="upper right", fontsize=9)
        self.fig.tight_layout()
        self.canvas.draw()

    # ----------------------------------------------------------
    #   BUTON İŞLEYİCİLERİ
    # ----------------------------------------------------------
    def calistir(self):
        if self.calisiyor:
            return

        # Parametreleri oku
        try:
            params = self._parametreleri_oku()
        except ValueError as e:
            messagebox.showerror("Hatalı Giriş",
                                 f"Parametreler hatalı:\n{e}")
            return

        # Durumu ayarla
        self.calisiyor   = True
        self.dur_istegi  = False
        self.btn_calistir.config(state="disabled")
        self.btn_durdur.config(state="normal")
        self.btn_sifirla.config(state="disabled")
        self._giriş_kilitle(True)

        # GA'yı başlat (after ile non-blocking)
        self.root.after(50, lambda: self._ga_calistir(params))

    def durdur(self):
        if self.calisiyor:
            self.dur_istegi = True
            self.durum_label.config(text="Durduruluyor...")

    def sifirla(self):
        if self.calisiyor:
            return
        self._grafigi_temizle()
        self.canvas.draw()
        self.lbl_maliyet.config(text="--- USD")
        self.lbl_nesil.config(text="Bulunduğu nesil: -")
        for sym in ["Ts", "Th", "R", "L"]:
            self.lbl_degiskenler[sym].config(text="-")
        for sym in ["g1", "g2", "g3", "g4"]:
            self.lbl_kisit[sym].config(text="-", fg="#1A3D1B")
        self.lbl_hata.config(text="Hata: -")
        self.durum_label.config(text="Hazır")
        self.ilerleme["value"] = 0

    def _giriş_kilitle(self, kilit):
        durum = "disabled" if kilit else "normal"
        for entry in self.parametre_giris.values():
            entry.config(state=durum)
        for emin, emax in self.sinir_girisi.values():
            emin.config(state=durum)
            emax.config(state=durum)

    def _parametreleri_oku(self):
        try:
            p = {
                "pop_boyut":        int(self.parametre_giris["pop_boyut"].get()),
                "iterasyon":        int(self.parametre_giris["iterasyon"].get()),
                "turnuva_boyutu":   int(self.parametre_giris["turnuva_boyutu"].get()),
                "caprazlama_orani": float(self.parametre_giris["caprazlama_orani"].get()),
                "mutasyon_orani":   float(self.parametre_giris["mutasyon_orani"].get()),
                "elitizm":          int(self.parametre_giris["elitizm"].get()),
                "ceza_katsayisi":   float(self.parametre_giris["ceza_katsayisi"].get()),
                "bit_degisken":     int(self.parametre_giris["bit_degisken"].get()),
            }
        except ValueError as e:
            raise ValueError(f"Sayısal değer beklendi: {e}")

        # Sınırları oku
        alt = np.zeros(4)
        ust = np.zeros(4)
        for i in range(4):
            alt[i] = float(self.sinir_girisi[i][0].get())
            ust[i] = float(self.sinir_girisi[i][1].get())
            if alt[i] >= ust[i]:
                raise ValueError(f"Değişken {i+1}: alt sınır üst sınırdan büyük")

        # Mantık kontrolleri
        if p["pop_boyut"] < 4:
            raise ValueError("Popülasyon boyutu en az 4 olmalı")
        if p["iterasyon"] < 1:
            raise ValueError("Jenerasyon sayısı en az 1 olmalı")
        if p["turnuva_boyutu"] < 2 or p["turnuva_boyutu"] > p["pop_boyut"]:
            raise ValueError("Turnuva boyutu 2 ile pop. boyutu arasında olmalı")
        if not 0 <= p["caprazlama_orani"] <= 1:
            raise ValueError("Çaprazlama oranı 0-1 arasında olmalı")
        if not 0 <= p["mutasyon_orani"] <= 1:
            raise ValueError("Mutasyon oranı 0-1 arasında olmalı")
        if p["elitizm"] < 0 or p["elitizm"] >= p["pop_boyut"]:
            raise ValueError("Elitizm 0 ile pop. boyutundan az olmalı")
        if p["bit_degisken"] < 4 or p["bit_degisken"] > 24:
            raise ValueError("Bit/değişken 4 ile 24 arasında olmalı")

        p["alt"] = alt
        p["ust"] = ust
        p["bit_degisken_dizi"] = np.array([p["bit_degisken"]]*4)
        return p

    # ----------------------------------------------------------
    #   GENETİK ALGORİTMA - ANA DÖNGÜ
    # ----------------------------------------------------------
    def _ga_calistir(self, p):
        rng = np.random.default_rng()

        toplam_bit = int(np.sum(p["bit_degisken_dizi"]))
        populasyon = rng.integers(0, 2, size=(p["pop_boyut"], toplam_bit))

        min_maliyet     = np.zeros(p["iterasyon"])
        ort_maliyet     = np.zeros(p["iterasyon"])
        en_iyi_tasarim  = np.zeros((p["iterasyon"], 4))

        # Grafik güncelleme aralığı (her N nesilde bir çiz)
        guncelleme_araligi = max(1, p["iterasyon"] // 50)

        self.ilerleme["maximum"] = p["iterasyon"]
        self.durum_label.config(text="Optimizasyon çalışıyor...")

        for nesil in range(p["iterasyon"]):
            # Durdurma kontrolü
            if self.dur_istegi:
                self.durum_label.config(
                    text=f"Durduruldu (nesil {nesil}/{p['iterasyon']})")
                break

            # 1. Değerlendirme
            maliyetler, tasarimlar, ihlaller = populasyon_degerlendir(
                populasyon, p["alt"], p["ust"],
                p["bit_degisken_dizi"], p["ceza_katsayisi"]
            )
            uygunluk = -maliyetler
            en_iyi_idx = int(np.argmax(uygunluk))

            min_maliyet[nesil] = -uygunluk[en_iyi_idx]
            gecerli = ihlaller <= 0
            if gecerli.any():
                ort_maliyet[nesil] = np.mean(maliyetler[gecerli])
            else:
                ort_maliyet[nesil] = np.mean(maliyetler)
            en_iyi_tasarim[nesil] = tasarimlar[en_iyi_idx]

            # 2. Yeni populasyon
            yeni_pop = np.zeros_like(populasyon)
            elitler = np.argsort(uygunluk)[::-1][:p["elitizm"]]
            yeni_pop[:p["elitizm"]] = populasyon[elitler]

            idx = p["elitizm"]
            while idx < p["pop_boyut"]:
                e1 = turnuva_sec(populasyon, uygunluk, p["turnuva_boyutu"], rng)
                e2 = turnuva_sec(populasyon, uygunluk, p["turnuva_boyutu"], rng)
                if rng.random() < p["caprazlama_orani"]:
                    c1, c2 = tek_noktali_caprazla(e1, e2, rng)
                else:
                    c1, c2 = e1.copy(), e2.copy()
                c1 = bit_flip_mutasyon(c1, p["mutasyon_orani"], rng)
                c2 = bit_flip_mutasyon(c2, p["mutasyon_orani"], rng)
                yeni_pop[idx] = c1
                if idx + 1 < p["pop_boyut"]:
                    yeni_pop[idx + 1] = c2
                idx += 2
            populasyon = yeni_pop

            # 3. Arayüz güncelleme
            self.ilerleme["value"] = nesil + 1
            if (nesil + 1) % guncelleme_araligi == 0 or nesil == p["iterasyon"] - 1:
                self._grafigi_guncelle(min_maliyet, ort_maliyet, nesil + 1)
                self.durum_label.config(
                    text=f"Nesil {nesil+1}/{p['iterasyon']}  |  "
                         f"En iyi: {min_maliyet[nesil]:.2f} USD")
            self.root.update()

        # Bitiş
        gecerli_nesiller = nesil + 1
        if gecerli_nesiller > 0:
            en_iyi_nesil   = int(np.argmin(min_maliyet[:gecerli_nesiller]))
            en_iyi_maliyet = float(min_maliyet[en_iyi_nesil])
            en_iyi_x       = en_iyi_tasarim[en_iyi_nesil]
            self._sonuclari_goster(en_iyi_x, en_iyi_maliyet, en_iyi_nesil + 1)
            self._grafigi_guncelle(min_maliyet, ort_maliyet, gecerli_nesiller)

            if not self.dur_istegi:
                self.durum_label.config(
                    text=f"Tamamlandı  ·  Optimum: {en_iyi_maliyet:.2f} USD"
                         f" (nesil {en_iyi_nesil+1})")

        # Durumu sıfırla
        self.calisiyor = False
        self.btn_calistir.config(state="normal")
        self.btn_durdur.config(state="disabled")
        self.btn_sifirla.config(state="normal")
        self._giriş_kilitle(False)

    def _sonuclari_goster(self, x, maliyet, nesil):
        self.lbl_maliyet.config(text=f"{maliyet:.2f} USD")
        self.lbl_nesil.config(text=f"Bulunduğu nesil: {nesil}")

        for sym, deger in zip(["Ts", "Th", "R", "L"], x):
            self.lbl_degiskenler[sym].config(text=f"{deger:.4f}")

        g1, g2, g3, g4 = kisitlari_hesapla(*x)
        for sym, gd in zip(["g1", "g2", "g3", "g4"], [g1, g2, g3, g4]):
            renk = "#2C5F2D" if gd <= 1e-3 else "#B85042"
            simge = "✓" if gd <= 1e-3 else "✗"
            self.lbl_kisit[sym].config(text=f"{gd:+.3f} {simge}", fg=renk)

        hata = 100 * abs(maliyet - 6059.7143) / 6059.7143
        renk = "#2C5F2D" if hata < 5 else "#B85042"
        self.lbl_hata.config(text=f"Hata: %{hata:.2f}", fg=renk)


# =============================================================================
#  ANA PROGRAM
# =============================================================================

if __name__ == "__main__":
    root = tk.Tk()
    app = GA_UI(root)
    root.mainloop()