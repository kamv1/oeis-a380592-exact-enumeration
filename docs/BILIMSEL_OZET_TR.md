# Bilimsel araştırma özeti

**Konu:** Eşit puanla tamamlanan çift devreli futbol liglerinin tam sayımı (OEIS A380592).

## Araştırma problemi

n etiketli takım, her rakiple biri iç sahada diğeri deplasmanda olmak üzere iki maç yapar. Galibiyet 3, beraberlik 1, mağlubiyet 0 puandır. Toplam n(n−1) maçın her biri üç sonuca sahiptir. Tüm takımların sezonu eşit puanla bitirdiği farklı maç sonucu atamalarının sayısını, yaklaşık bir yöntem kullanmadan hesaplıyoruz.

## Yöntem

Jehn, Habermann ve Lavrov (2025) tarafından sunulan çalışmada n=8'e kadar değerler hesaplanmış; iki maçın altı ağırlıklı ortak sonucu ve permütasyon simetrisi kullanılmıştır. Mevcut doğrulama projesinde bu model, kalan puan hedeflerinin dinamik programlamayla tam sayımına dönüştürülmüştür. Takımların etiketleri korunur, eşdeğer alt problemler sıralanarak önbelleğe alınır ve çokterimli katsayılarla etiketli atamaların çoklukları geri kazanılır. İmkânsız alt problemlerin elenmesi kanıtlanmış gerekli koşullara dayanır.

## Bulgular

| n | Tam durum sayısı |
|---:|---:|
| 9 | 6939097800033895442470737 |
| 10 | 121040215950296718995771508111153 |

n=9 sonucu Mete tarafından bildirilen aday sayı ile tam olarak örtüşmektedir. n=10 için bu projede bağımsız bir hesaplama yapılmış olup Mete'nin n=10 değeri ile karşılaştırma henüz yapılmamıştır.

## Bağımsız çapraz kontroller

- n=1,…,8 değerlerinin bilinen terimlerle karşılaştırılması; n≤4 için Python ile doğrudan kaba kuvvet sayımı.
- Eşit ortak puanın 2(n−1) ile 3(n−1) arasında olması ve toplam beraberlik sayısının n(3(n−1)−p) olması.
- Minimum puanın tek olasılığının tüm maçların beraberlikle sonuçlanması.
- Minimumun bir puan üzerindeki durum sayısının ağırlıklı sabit noktasız permütasyonlarla hesaplanması: n=9 için 53231104, n=10 için 1064630304.
- Beraberlik olmayan uç durumların bağımsız OEIS A007080 etiketli dengeli yönlü çizge değerleriyle örtüşmesi.
- n=9 için 9 ve 7 modüllerinde takım permütasyonlarının sabit nokta sayımı. Bu kontroller gerekli koşullardır; tek başlarına tüm basamakları ispatlamaz.

**Bilimsel statü:** Açık kaynak, tekrar üretilebilir hesaplama ve matematiksel yöntem raporu. Hakemli yayın veya OEIS tarafından kabul edilmiş yeni terim iddiası değildir. Başka araştırmacıların tam sayımı farklı algoritmalarla yeniden üretmesi teşvik edilmektedir. Yöntemin ayrıntıları, kanıtlar, deneysel bulgular ve kaynakça [İngilizce bilimsel araştırma notunda](RESEARCH_NOTE.md), hesaplama adımları [kullanım kılavuzunda](USER_MANUAL.md) yer alır.

## Yeni araştırma hedefi: n=14, ardından n=23

Hibrit tam sayım motoru, yeni kesin gerekli koşullar, bağımsız kök-birlikleri/Çin kalan teoremi testi, asal mertebeli sabit nokta sayımı ve tamamlanan puan dilimlerini kaydeden işletim aracı eklenmiştir. İlk hedef n=14 toplamını hesaplamaktır. n=14 için 26, 27, 28, 38 ve 39 ortak puanlı liglerin kesin alt toplamları bulunmuş; mod 7 ve mod 13 bağımsız kontrolleriyle uyum görülmüştür. 38 puan diliminde iki ayrı durum uzayı kullanan kesin sayım motoru aynı 55 basamaklı değeri üretmiştir. Diğer dokuz puan dilimi henüz tamamlanmamıştır. n=23 için sadece ilk iki puan dilimi hesaplanmıştır. Araştırma aracında otomatik süre sınırı yoktur; isteyen kullanıcı isteğe bağlı sınır belirleyebilir. [Araştırma yol haritası](../experimental/README.md) ve [matematiksel yöntem](HYBRID_METHOD.md).
