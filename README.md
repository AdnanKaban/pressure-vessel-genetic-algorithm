# Basınçlı Kap Tasarımı Optimizasyonu - Genetik Algoritma

Bu proje, klasik mühendislik optimizasyon problemlerinden biri olan basınçlı kap tasarımı problemini Genetik Algoritma ile çözmek için geliştirilmiştir. Amaç; kabuk kalınlığı, kapak kalınlığı, iç yarıçap ve uzunluk değerlerini belirleyerek toplam üretim maliyetini mümkün olduğunca düşürmektir.

Proje yalnızca algoritma çıktısı üretmekle kalmaz; kullanıcı dostu bir Tkinter arayüzü üzerinden parametrelerin değiştirilmesine, optimizasyon sürecinin takip edilmesine ve sonuçların grafiksel olarak incelenmesine imkân verir.

## Ekran Görüntüsü

> Görseli repoya eklemek için örnek olarak `assets/arayuz.png` yolunu kullanabilirsiniz.

![Uygulama Arayüzü](assets/arayuz.png)

## Problem Tanımı

Basınçlı kap tasarımında dört temel değişken optimize edilir:

| Değişken | Açıklama | Birim |
|---|---|---|
| `Ts` | Silindirik kabuğun kalınlığı | inç |
| `Th` | Kapak kalınlığı | inç |
| `R` | İç yarıçap | inç |
| `L` | Silindirik kısmın uzunluğu | inç |

Amaç fonksiyonu, toplam maliyeti hesaplar:

```text
f(x) = 0.6224·Ts·R·L + 1.7781·Th·R² + 3.1661·Ts²·L + 19.84·Ts²·R
```

Tasarım sürecinde kalınlık, hacim ve uzunluk gibi mühendislik kısıtları dikkate alınır. Kısıt ihlalleri, ceza katsayısı yöntemiyle maliyet fonksiyonuna eklenir.

## Kullanılan Yöntem

Projede ikili kodlama tabanlı Genetik Algoritma yaklaşımı kullanılmıştır. Her birey, tasarım değişkenlerini temsil eden bit dizilerinden oluşur. Popülasyon her nesilde değerlendirilir ve daha düşük maliyetli çözümlere doğru evrilir.

Kullanılan temel GA bileşenleri:

- Turnuva seçimi
- Tek noktalı çaprazlama
- Bit-flip mutasyon
- Elitizm
- Ceza fonksiyonu ile kısıt kontrolü

## Arayüz Özellikleri

Uygulama arayüzü üzerinden aşağıdaki değerler değiştirilebilir:

- Popülasyon boyutu
- Jenerasyon sayısı
- Turnuva boyutu
- Çaprazlama oranı
- Mutasyon oranı
- Elitizm sayısı
- Ceza katsayısı
- Değişken başına bit sayısı
- Tasarım değişkenlerinin minimum ve maksimum sınırları

Optimizasyon tamamlandığında arayüzde şu bilgiler gösterilir:

- Minimum maliyet
- En iyi tasarım değişkenleri
- Kısıtların sağlanma durumu
- Literatür değerine göre hata oranı
- Yakınsama eğrisi

## Gereksinimler

Projeyi çalıştırmak için Python 3 kurulu olmalıdır.

Gerekli Python kütüphaneleri:

```bash
pip install numpy matplotlib
```

`tkinter` çoğu Python kurulumuyla birlikte gelir. Eğer sisteminizde eksikse Python kurulumunuza göre ayrıca yüklemeniz gerekebilir.

## Çalıştırma

Öncelikle projeyi bilgisayarınıza indirin:

```bash
git clone https://github.com/kullanici-adiniz/repo-adi.git
cd repo-adi
```

Ardından Python dosyasını çalıştırın:

```bash
python main.py
```

Dosya adını farklı kullandıysanız komuttaki `main.py` kısmını kendi dosya adınızla değiştirmeniz yeterlidir.

## Örnek Sonuç

Varsayılan parametrelerle yapılan çalıştırmalarda algoritma, literatürde bilinen optimum değere yakın çözümler üretebilmektedir. Genetik algoritmalar rastgelelik içerdiği için her çalıştırmada küçük farklılıklar oluşabilir.

Örnek bir çalıştırmada elde edilen sonuç:

```text
Minimum maliyet: 6184.23 USD
Literatür değeri: 6059.71 USD
Hata oranı: %2.05
```

## Proje Yapısı

Önerilen klasör yapısı:

```text
basincli-kap-ga/
│
├── main.py
├── README.md
└── assets/
    └── arayuz.png
```

## Geliştirme Notları

Bu çalışma, Genetik Algoritma mantığını mühendislik tasarım problemi üzerinde uygulamalı olarak göstermek amacıyla hazırlanmıştır. Parametrelerin arayüz üzerinden değiştirilebilmesi sayesinde farklı popülasyon, mutasyon ve çaprazlama değerlerinin sonuca etkisi kolayca gözlemlenebilir.

İleride projeye farklı seçim yöntemleri, çoklu çalıştırma karşılaştırmaları, sonuçların dosyaya kaydedilmesi veya 3B tasarım görselleştirmesi gibi ek özellikler eklenebilir.
