# Bir grafı lineer sisteme dönüştürmek

Bu rehberin ilk hedefi, dört düğümlü örneği kâğıtta çözebilmen. İkinci hedefi, ölçüm tablosundaki bir sayıyı ham veriye kadar izleyebilmen. [Çalışma defterini](../notebooks/explore.ipynb) bu sırayla kullanabilirsin.

## 1. Graf, komşuluk, derece ve yoğunluk

Bir graf $G=(V,E)$ düğümler ve onları bağlayan kenarlardan oluşur. Burada kenarlar yönsüz ve birim ağırlıklı. Bir düğüm kendisine bağlanmaz ve iki düğüm arasında en fazla bir kenar vardır. $n=|V|$ ve $m=|E|$ olsun. $i$ ile $j$ arasında kenar varsa $A_{ij}=1$, yoksa $0$. Yönsüzlükten $A=A^\top$. $d_i=\sum_j A_{ij}$, $i$ düğümünün derecesidir. Her kenar iki uca değdiğinden $\sum_i d_i=2m$.

Olası kenar sayısı $\binom n2=n(n-1)/2$ olduğundan yoğunluk $\delta=2m/[n(n-1)]$ olur. Yol grafında $m=n-1$ ve $\delta=2/n$. Tam grafta $\delta=1$. Aynı yoğunluğa sahip iki grafın kenarları farklı yerlerde bulunabilir.

| Aile | Yapı | Bu deneyde neyi gösterir? |
|---|---|---|
| Yol | Ardışık düğümler bağlı | Bir boyutlu, uzun ve çok seyrek bir sistem |
| Çevrim | Yolun iki ucu da birbirine bağlı | Bütün derecelerin 2 olduğu kontrol örneği |
| Kare ızgara | Yatay ve düşey komşular bağlı | İki boyutlu yayılma, köşede 2 ve içte 4 komşu |
| Erdős–Rényi | Her olası kenar bağımsız olarak $p$ olasılıkla seçilir | Derece değişkenliği ve yoğunluk deneyi |
| Tam graf | Bütün farklı düğüm çiftleri bağlı | Yoğun olmasına karşın iki özdeğerli indirgenmiş sistem |

## 2. Birinci elle çözüm örneği

Dört düğümü $0-1-2-3$ biçiminde bağla. Dereceler $(1,2,2,1)$, yoğunluk $6/12=1/2$. Düğüm sırasını sabit tut.

$$
A=\begin{pmatrix}
0&1&0&0\\
1&0&1&0\\
0&1&0&1\\
0&0&1&0
\end{pmatrix},\qquad
D=\begin{pmatrix}
1&0&0&0\\
0&2&0&0\\
0&0&2&0\\
0&0&0&1
\end{pmatrix}.
$$

Kombinatoryal graf Laplasyeni $L=D-A$ olur. Çarpımın her bileşeni $(Lz)_i=\sum_{j\sim i}(z_i-z_j)$ biçimindedir. Bu ifade düğümdeki değerin komşularına göre farklarını toplar.

$$
L=\begin{pmatrix}
1&-1&0&0\\
-1&2&-1&0\\
0&-1&2&-1\\
0&0&-1&1
\end{pmatrix}.
$$

### Neden tekil?

Tersi olmayan bir kare matrise tekil denir. Her satırın toplamı $d_i-d_i=0$. Dolayısıyla $L\mathbf 1=0$, fakat $\mathbf 1\ne0$. Çekirdekte sıfırdan farklı vektör bulunduğu için $L$ tekildir. Bu kısım için bağlantılılık gerekmez. Eğer $Lz=f$ ise her $c$ için $L(z+c\mathbf 1)=f$. Potansiyellerin tamamını aynı miktarda kaydırmak farkları korur.

$L$ simetrik olduğundan tüm özdeğerleri gerçektir. $Lv=\lambda v$, $v\ne0$ eşitliği, $v$ doğrultusunun çarpımda yalnızca $\lambda$ ile ölçeklendiğini anlatır. Şimdi

$$
z^\top Lz
= \sum_i d_i z_i^2-\sum_{i,j} A_{ij}z_i z_j
= \sum_{\{i,j\}\in E}(z_i-z_j)^2\ge0.
$$

Son toplamda her kenar bir kez yer alır. Bu, pozitif yarı tanımlılıktır. Bir özvektör için $v^\top Lv=\lambda\|v\|_2^2\ge0$ olduğundan tüm özdeğerler negatif olmayan sayılardır. Enerji ancak tüm komşu değerler eşitse sıfır olur. Bağlantılı bir grafta her düğüm çifti bir yolla birleşir. O halde tek serbestlik ortak sabittir. Çekirdek boyutu 1, rank $n-1$ ve $0=\lambda_1<\lambda_2$ olur. Ayrık $c$ bileşende $c$ bağımsız sabit bulunur.

Dört düğümlü yolun tam Laplasyeninin özdeğerleri $0,2-\sqrt2,2,2+\sqrt2$. Sıfır özdeğer nedeniyle tam matrisin 2-normundaki koşul sayısı sonsuzdur. $\lambda_2$ cebirsel bağlantılılık olarak bilinir. Bir düğümün sabitlenmesinden sonra oluşan matrisin en küçük özdeğeri genel olarak $\lambda_2$ değerinden farklıdır.

### Bir referans seçmek

Tam denklemde $\mathbf 1^\top f=0$ gerekir. Bağlantılı durumda bu aynı zamanda yeterlidir, çünkü simetrik matrisin görüntüsü çekirdeğinin dik tümleyenidir. $z_0=0$ seçip 0. satır ve sütunu sil. Kalan bilinmeyenler $x=(z_1,z_2,z_3)^\top$.

$$
B=L_{1:,\;1:}=\begin{pmatrix}
2&-1&0\\
-1&2&-1\\
0&-1&1
\end{pmatrix},\qquad
x_*=\begin{pmatrix}1\\2\\3\end{pmatrix},\qquad
b=Bx_*=\begin{pmatrix}0\\0\\1\end{pmatrix}.
$$

Buradaki $B$ kodda `matrix`, $x_*$ ise `truth` adını alır. İlk köşegen elemanı 2 olarak kaldı. Önce düğümü graftan silip dereceleri yeniden hesaplarsan bu eleman 1 olur ve dış referans kaybolur.

Her $x\ne0$ için başına sıfır ekleyip $z=(0,x^\top)^\top$ yaz. Bu vektör sabit olamaz. Bağlantılılık ve enerji eşitliği birlikte $x^\top Bx=z^\top Lz>0$ verir. Böylece $B$ simetrik pozitif tanımlıdır. İngilizce kısaltması SPD. Tüm özdeğerleri pozitif, çözümü tektir. Örnekte $L(0,1,2,3)^\top=(-1,0,0,1)^\top$. Atılan denklemdeki yük, kalan yüklerin toplamının ters işaretlisidir.

Sistemi elle çözmek için son satırdan $x_3=x_2+1$ bul. Bunu ikinci satıra yerleştirmek $x_2=x_1+1$ verir. İlk satır $2x_1=x_2$ olduğundan sonuç $(1,2,3)^\top$. Enerjiyi iki yoldan denetle. $x_*^\top b=3$ ve üç kenardaki kare farkların toplamı $1+1+1=3$.

## 3. İkinci örnek ve kısa bir sınama

Üçgen grafında her düğüm diğer ikisine bağlıdır. $\mathbf 1\mathbf 1^\top$ tüm girişleri 1 olan matristir.

$$
A=\begin{pmatrix}0&1&1\\1&0&1\\1&1&0\end{pmatrix},\quad
D=2I_3,\quad
L=\begin{pmatrix}2&-1&-1\\-1&2&-1\\-1&-1&2\end{pmatrix}.
$$

$$
B=\begin{pmatrix}2&-1\\-1&2\end{pmatrix},\quad
P=2I_2,\quad
P^{-1}=\tfrac12 I_2,\quad
x_*=\binom{1}{2},\quad b=\binom{0}{3}.
$$

$(1,1)^\top$ ve $(1,-1)^\top$ için $Bv$ çarpımını yap. Özdeğerler 1 ve 3. Tam $L$ için özdeğerler 0, 3, 3. Jacobi iki özdeğeri de ikiye böler ve oranı değiştirmez.

**Kendini dene.** Dört düğümlü yolun 0 yerine 1 numaralı düğümünü sabitle. Kalan sıra $(0,2,3)$ olsun. Beklenen $B$ aşağıdadır. Tekil olmamasının nedenini bağlantılılıkla açıkla.

$$
B=\begin{pmatrix}1&0&0\\0&2&-1\\0&-1&1\end{pmatrix}.
$$

## 4. Doğrudan yöntem ve CG

### Seyrek doğrudan çözüm

`spsolve` bu projede SuperLU kullanır. Satır ve sütun permütasyonlarıyla $P_r B P_c=LU$ biçiminde bir ayrıştırma yapıp üçgensel sistemleri çözer. Buradaki alt üçgensel $L$, graf Laplasyeni sembolünden bağımsızdır. `COLAMD` sütun sıralaması, eleme sırasında daha önce sıfır olan konumların dolmasını azaltmayı amaçlar. Bu olaya *fill-in* denir. Yöntem genel terslenebilir sistemlerde çalışır. Bir SPD matriste Cholesky de mümkündür. Denenen SciPy çağrısı LU kullanır.

Aynı matriste birçok farklı sağ taraf varsa ayrıştırma bir kez yapılıp tekrar kullanılabilir. Burada her ölçüm bir sağ tarafı sıfırdan çözüyor. Önceki ayrıştırmayı kullanmak farklı bir araştırma sorusudur.

### Eşlenik gradyan

$B$ SPD ise $\phi(x)=\frac12 x^\top Bx-b^\top x$ kesin dışbükeydir ve $\nabla\phi(x)=Bx-b$. Minimumda $Bx=b$. Kalan $r_k=b-Bx_k$ negatif gradyandır. CG, $p_i^\top Bp_j=0$ koşulunu sağlayan eşlenik doğrultular seçer. Tam aritmetikte bu, önceki doğrultulardaki eniyilemeyi korur.

Başlangıçta $x_0=0$, $r_0=b$, $p_0=r_0$. Her adımda

$$
\alpha_k=\frac{r_k^\top r_k}{p_k^\top Bp_k},\qquad
x_{k+1}=x_k+\alpha_k p_k,\qquad
r_{k+1}=r_k-\alpha_k Bp_k.
$$

Kalan yeterince küçükse dur. Değilse

$$
\beta_k=\frac{r_{k+1}^\top r_{k+1}}{r_k^\top r_k},\qquad
p_{k+1}=r_{k+1}+\beta_k p_k.
$$

Paydanın pozitifliğini $p_k\ne0$ için SPD garanti eder. Dört düğümlü örnekte $p_0=(0,0,1)^\top$, $Bp_0=(0,-1,1)^\top$. İlk adım uzunluğu 1. Böylece $x_1=(0,0,1)^\top$, $r_1=(0,1,0)^\top$. İlk iki kalanın normu da 1. Öklid normunun her adımda kesin küçülmesini bekleme.

| Adım sonu | $x_k^\top$ | $r_k^\top$ |
|---|---|---|
| 0 | $(0,0,0)$ | $(0,0,1)$ |
| 1 | $(0,0,1)$ | $(0,1,0)$ |
| 2 | $(0,1,2)$ | $(1,0,0)$ |
| 3 | $(1,2,3)$ | $(0,0,0)$ |

CG'nin tam aritmetikte en fazla $n-1$ adımda bitmesi, indirgenmiş uzayın boyutundan gelir. Kayan noktada eşleniklik kaybolabilir. Örneğin 1.000 düğümlü yolda $10^{-10}$ toleransı ile 999 bilinmeyen için 1.000 CG adımı ölçüldü.

## 5. Jacobi, koşul sayısı ve yakınsama

$P=\operatorname{diag}(B)$ olsun. Jacobi'de $z_k=P^{-1}r_k$ hesaplanır. Yani her kalan bileşeni ilgili orijinal dereceye bölünür. Dört düğümlü yolda $P^{-1}=\operatorname{diag}(1/2,1/2,1)$. SciPy'nin `M` parametresine bu ters etkiyi veren `LinearOperator` geçilir. `P` matrisinin kendisini geçirirsen algoritmaya farklı bir işlem yaptırırsın.

PCG için $p_0=z_0$ ile başla. CG'deki $r_k^\top r_k$ terimlerini $r_k^\top z_k$ ile değiştir. Yön güncellemesini $p_{k+1}=z_{k+1}+\beta_k p_k$ yap. Bu işlem, $y=P^{1/2}x$ değişkeniyle aşağıdaki SPD sisteme CG uygulamaya eşdeğerdir.

$$
(P^{-1/2}BP^{-1/2})y=P^{-1/2}b.
$$

$P^{-1}B$ genellikle Öklid iç çarpımında simetrik değildir. Bu nedenle spektral incelemede simetrik eşdeğer kullanılır. Dereceler sabitse $P=dI$ olur. Bütün özdeğerler aynı oranda ölçeklenir, aralarındaki oran değişmez. Rastgele graflarda derece farkları daha büyüktür. Ölçekleme yararlı olabilir ama daha hızlı çalışacağını garanti etmez.

### Koşul sayısı ne anlatır?

Terslenebilir matrisin 2-normundaki koşul sayısı $\kappa_2(B)=\|B\|_2\|B^{-1}\|_2$. SPD durumda bu $\lambda_{\max}/\lambda_{\min}$ olur. En küçük ve en büyük özdeğerler birbirinden çok uzaksa bazı yönlerde çok küçük bir yük değişimi büyük bir çözüm değişikliği yaratabilir.

$e_k=x_*-x_k$ ve $\|e\|_B=\sqrt{e^\top Be}$ için klasik üst sınır

$$
\frac{\|e_k\|_B}{\|e_0\|_B}
\le 2\left(\frac{\sqrt{\kappa}-1}{\sqrt{\kappa}+1}\right)^k .
$$

Bu ifade bağıl enerji hatası için bir üst sınırdır. Kodun durma koşulu ise bağıl Öklid kalanını denetliyor. Özdeğer kümeleri ve başlangıç hatasının yönleri önemli. Tam grafta $B=nI-\mathbf1\mathbf1^\top$. Sabit yönde özdeğer $n-(n-1)=1$, bu yöne dik uzayda $n$. $q(t)=(1-t)(1-t/n)$ polinomu iki özdeğeri de sıfırlar ve $q(0)=1$. CG'nin hata polinomu açısından iki adım yeterlidir.

### Kodun kullandığı özdeğer formüllerini türetmek

İndirgenmiş yol ve çevrimde iç satırlarda $-u_{i-1}+2u_i-u_{i+1}=\lambda u_i$. $u_i=\sin(i\theta)$ koy. Toplam formülünden $\lambda=2-2\cos\theta=4\sin^2(\theta/2)$. Son biçim küçük açılarda birbirine çok yakın sayıların çıkarılmasını önler.

- Çevrimde sabitlenen düğüm her iki sınırda görünür. $u_0=u_n=0$ koşullarından $\theta_j=j\pi/n$.
- Yolun serbest ucunda köşegen 1. İç satır kuralını $u_n=u_{n-1}$ şartıyla sürdür. Buradan $\theta_j=(2j-1)\pi/(2n-1)$.
- Jacobi ile ölçeklenmiş yol için $Bu=\mu Pu$ yaz. İçte $\mu=1-\cos\theta$. Serbest uçta $u_{n-2}=\cos\theta\, u_{n-1}$ elde edilir. Böylece $\cos((n-1)\theta)=0$ ve $\theta_j=(2j-1)\pi/[2(n-1)]$.

Her üç durumda $j=1,\ldots,n-1$. En küçük için ilk, en büyük için son açıyı kullan. Izgara ve rastgele graflarda `eigsh` en büyük özdeğeri doğrudan arar. En küçük için sıfıra yakın özdeğerleri öne çıkaran *shift-invert* dönüşümü kullanır. Bu işlem ters matrisi açıkça kurmadan lineer sistemler çözer. Ek ayrıştırma pahalı olabildiğinden `spectrum_s` ayrı tutulur.

## 6. Hata, kalan ve hesaplama maliyeti

Kalan $r=b-Bx$ denklemin ne ölçüde sağlandığını, hata $e=x_*-x$ gerçek çözüme uzaklığı gösterir. $r=Be$ olduğundan

$$
\frac{\|e\|_2}{\|x_*\|_2}
\le \|B^{-1}\|_2\|B\|_2\frac{\|r\|_2}{\|b\|_2}.
$$

Neden? $\|e\|_2\le\|B^{-1}\|_2\|r\|_2$ ve $\|b\|_2\le\|B\|_2\|x_*\|_2$. İki eşitsizliği birleştir. 2.000 düğümlü yolda $\kappa_2\approx6{,}48\cdot10^6$ ve CG kalanı $9{,}52\cdot10^{-9}$. Üst sınır yaklaşık $0{,}0617$, ölçülen bağıl hata $0{,}004858$. Bu sayı yüzdeye çevrilince yaklaşık %0,486 eder.

Deneyden sonra [ayrı bir kontrol](../experiments/path_error.py) yapıldı. En küçük özdeğerin birim özvektörü $q$ için $(q^\top e)^2/(e^\top e)\approx0{,}999814$. Hata vektörünün **kare normunun** neredeyse tamamı tek bir düzgün değişen yönde. $B$ bu yönü yaklaşık $6{,}17\cdot10^{-7}$ ile çarptığından kalan küçük görünüyor. Bu yorum yalnızca incelenen girdiye aittir.

### Karmaşıklık

$N=n-1$ ve $s=\operatorname{nnz}(B)$ olsun. Birim ağırlıklı basit bağlantılı grafta $s=N+2(m-d_0)$. Köşegenin bütün elemanları pozitif, sabit düğüme değmeyen her kenar iki simetrik giriş getirir.

| İşlem | Yaklaşık maliyet | Dikkat edilecek nokta |
|---|---|---|
| CSR depolama | $O(s+N)$ bellek | Değerler, sütun indeksleri ve satır başlangıçları |
| CG'nin bir adımı | $O(s+N)$ zaman | Matris-vektör çarpımı ile vektör işlemleri |
| $k$ adım CG | $O(k(s+N))$ zaman | $k$ topolojiye ve sağ tarafa bağlıdır |
| Jacobi uygulaması | $O(N)$ zaman | Ters köşegen saklanır. CSR içinden köşegenin bulunması ayrıca ölçülür |
| Seyrek LU | Sıralama ve dolguya bağlı | Yoğun durumda kübik iş ve karesel bellek gerekebilir |

Tam grafta bu uygulama matrisi açıkça depolar. Özel $nI-\mathbf1\mathbf1^\top$ formülünden yararlanan farklı bir uygulama bir matris-vektör çarpımını doğrusal zamanda yapabilirdi. Ölçümleri yorumlarken veri temsilini belirt.

## 7. Kaynak makaleyle bağlantı

[Gao, Kyng ve Spielman'ın SIAM makalesi](https://epubs.siam.org/doi/abs/10.1137/24M1673577) ve [yazarların metni](https://rasmuskyng.com/papers/GKS25.pdf) negatif olmayan ağırlıklı Laplasyenler dâhil, köşegen baskın ve köşegen dışı elemanları pozitif olmayan simetrik sistemler üzerinde durur. Amaç, zorlu örneklerde de yararlı olan seyrek bir önkoşullandırıcı kurmaktır. [ETH Algorithms and Optimization Group](https://algopt.inf.ethz.ch/) graf algoritmaları, dışbükey eniyileme, sayısal lineer cebir ve karmaşıklık konularını birlikte inceler.

Şu blok matriste ilk değişkeni ele. $d>0$ ve $w$ komşulara giden kenar ağırlıklarını göstersin.

$$
\begin{pmatrix}d&-w^\top\\-w&C\end{pmatrix}
\quad\longrightarrow\quad
S=C-\frac{ww^\top}{d}.
$$

Bu $S$ bir Schur tümleyenidir. İki komşu arasında $w_iw_j/d$ ağırlığına karşılık gelen yeni bir etkileşim oluşur. Üç yapraklı bir yıldızın merkezini elersen $d=3$, $w=(1,1,1)^\top$, $C=I$. Kalan üç yaprak arasında ağırlığı $1/3$ olan bir üçgen çıkar. Derece büyüdükçe tam güncelleme çok sayıda kenar doğurabilir.

AC(k) bu güncellemeyi örnekleyerek yaklaşık bir Cholesky çarpanı üretir. Kenar katkılarını $k$ parçaya ayırmak örneklemeyi ve dayanıklılık ile ek maliyet arasındaki dengeyi değiştirir. Yazarlar kendi varyantlarının başarımını deneysel olarak inceler. Bu projede ne bu örnekleme ne de yaklaşık Cholesky uygulanıyor. Ortak soru, önkoşullandırıcının maliyetini iterasyon kazancıyla karşılayıp karşılamadığıdır. Buradaki `seed` değerleri graf ve girdiler içindir. AC(k)'nin rastgele elemesiyle karıştırma.

CG ve önkoşullandırma için [Hestenes ve Stiefel](https://nvlpubs.nist.gov/nistpubs/jres/049/jresv49n6p409_a1b.pdf), [Netlib Templates](https://netlib.org/templates/templates.pdf) ve [Demmel'in ders notları](https://people.eecs.berkeley.edu/~demmel/ma221_Fall09/Lectures/Lecture_26.html) iyi başlangıç kaynaklarıdır.

## 8. Python kodunu hangi sırayla okumalı?

1. [graphs.py](../src/graphs.py) içindeki `make_graph`, NetworkX grafını ve deneme günlüğünü döndürür. `fast_gnp_random_graph` bağımsız kenar modelini üretir. `nx.is_connected` başarısızsa aynı boyutta bir sonraki tohum denenir. İlk 55 çekilişin hepsi bağlantılı çıktı. Yeniden deneme kuralı, dağılımı bağlantılı olma koşuluna bağlar.
2. `grounded_laplacian` sıralı bir düğüm listesiyle tam $L$ matrisini kurar. `keep` bir mantıksal maske. Önce satırları, sonra sütunları seçer. `csr_matrix` satır tabanlı seyrek saklama sağlar. `manufactured_system` içinde `@` matris-vektör çarpımıdır. İki vektör arasındaki `*` ise eleman bazlı çarpmadır.
3. [solvers.py](../src/solvers.py) içindeki `solve` çözüm, ölçüm sözlüğü ve isteğe bağlı geçmiş döndürür. `callback` her CG adımında bir çağrılır. `nonlocal count` dıştaki sayacı günceller. Zamanlamada bu sayaç çalışır. `trace=True` olduğunda her adımın kalanı yeniden hesaplanır ve zaman raporlanmaz. [SciPy CG belgesi](https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.linalg.cg.html) sıfır dönüş kodunu ve `M` parametresini açıklar.
4. [spectrum.py](../src/spectrum.py) formül veya `eigsh` kullanır. Sonucu küçük matrislerde yoğun `eigvalsh` ile karşılaştıran [testleri](../tests/test_math.py) incele. Büyük deneylerde `toarray()` çağrılmaz.
5. [design.py](../experiments/design.py) graf ailelerini, olasılıkları ve tohumları belirler. [run.py](../experiments/run.py) her grafı bir kez kurar. Aynı $B$, $b$ ve $x_*$ bütün yöntemlere aktarılır. Altı tekrarda üç yöntemin altı olası sırası birer kez kullanılır. Ek toleranslarda iki yöntemin iki sırası üçer kez kullanılır.
6. [summary.py](../experiments/summary.py) önce graf örneği başına başarılı tekrarları, sonra aynı tasarıma ait örnekleri özetler. Bir başarısızlık olsa ham tabloda kalır ve grup eksik işaretlenir. [verify.py](../experiments/verify.py) sıraları, hash değerlerini, zaman toplamlarını, kalanı, iterasyonları ve özetleri sınar. [plot.py](../experiments/plot.py) yalnızca tamamlanan karşılaştırmaları çizer.

### Neden böyle ölçüldü?

Ana deneyde `rtol=1e-8` ve `atol=0` olduğundan koşul $\|r\|_2\le10^{-8}\|b\|_2$. Doğrudan çözümde bu sonradan uygulanan kalite denetimidir. `info=0` iteratif çözücünün normal bitişini bildirir. Ayrıca dönen çözüm ve ölçütler sonlu olmalı, yeniden hesaplanan kalan eşiği geçmemelidir. İterasyon sınırının dolması başarısızlıktır.

- Bir kez ısınma yapılıyor. Sonra altı kez `time.perf_counter()` ile süre farkı alınıyor. Kurulum maliyeti her tekrarda ölçülüyor. `total_s` her satırda `setup_s + solve_s`. Ayrı ayrı alınmış medyanların toplamı, toplamın medyanına eşit olmak zorunda değil.
- Beş rastgele grafın her biri için altı ölçüm var. Tek bir yöntem için 30 satır bulunması 30 bağımsız graf olduğu anlamına gelmez. Önce her grafın altı ölçümünün medyanını, sonra bu beş medyanın medyanını al.
- Medyan sıralanmış dizinin ortasıdır. Ortalama bütün değerlere duyarlıdır. Örnek standart sapması $s=\sqrt{\sum_i(t_i-\bar t)^2/(R-1)}$. IQR, üçüncü ve birinci çeyrek arasındaki farktır. Grafiklerde çubukların alt ve üst uçları bu iki çeyrektir. Bunlar güven aralığı değildir.
- Deney sayısını elle kontrol et. Boyut için $5+5+5+25+4=44$ sistem ve yoğunluk için $6\cdot5=30$ sistem. $74\cdot3\cdot6=1332$ birincil ölçüm. Ek toleranslar $7\cdot3\cdot2\cdot6=252$ ölçüm daha getiriyor. Toplam 1.584. İkinci çalıştırmanın kayıtları `results/replay/` içinde ayrı.

## 9. Mac'te kendin doğrula

Terminal'de proje klasörünü aç. Mevcut yerel kopyada `.venv` hazır. ZIP'i başka bir konuma açtıysan önce o konumda `python3.13 -m venv .venv` çalıştır, ardından ortamı etkinleştirip `python -m pip install -r requirements.txt` ile bağımlılıkları kur. Yerel ortamı taşımaya çalışma.

```bash
cd ~/Desktop/graph-laplacian-solver-analysis
source .venv/bin/activate
python -m pip check
python -m pytest -q
python -m experiments.compare
jupyter notebook notebooks/explore.ipynb
```

Defteri baştan sona çalıştır. Terminal'e dönmek için Jupyter sunucusunu kapat veya aynı klasörde ortamı etkinleştirdiğin ikinci bir Terminal penceresi kullan. `compare` kayıtlı iki ölçüm setindeki süre dışı verileri karşılaştırır. Yeni bir deney yapmak için aşağıdaki komutları kullan.

```bash
python -m experiments.run --out rerun/results
python -m experiments.verify rerun/results
python -m experiments.path_error rerun/results
python -m experiments.plot --data rerun/results --out rerun/figures
```

`rerun/results` doluysa yeni bir klasör adı seç ve dört komutta da aynı adı kullan. Yeni süreler farklı çıkabilir. Kütüphane ya da işlemci değişirse yuvarlama da değişebilir. `python report/build.py` arşivdeki İngilizce metni ve görselleri kullanır. Yeni verilerle yeni bir rapor yazarken metin ve sayıları ayrıca gözden geçir.

### 36 ve 22 sayılarını kendin bul

Defterdeki ilk hücreyi çalıştırdıktan sonra yeni bir hücre aç.

```python
subset = runs.loc[
    runs["case"].str.startswith("size_er_1000_")
    & runs["rtol"].eq(1e-8)
    & runs["method"].isin(["cg", "jacobi"])
]
by_graph = subset.groupby(["case", "method"])[["iterations", "total_s"]].median()
print(by_graph)
print(by_graph.groupby(level="method").median())
```

CG için sayılar 35, 39, 36, 34 ve 40. Sırala ve ortadaki değeri al. PCG için beşinin de 22 olduğunu görmelisin. Süre azalışı $100(1-t_{\rm PCG}/t_{\rm CG})$ ile yaklaşık %30,1. Bu oran iki grup medyanından hesaplandı.

### Kendi katkını oluşturabileceğin küçük bir çalışma

Yeni bir defter hücresinde 12 düğümlü bir yolun ucunu ve orta düğümlerinden birini sırayla sabitle. Önce hangi seçimin koşul sayısını düşüreceğine dair tahminini yaz. Sonra yalnızca bu küçük örnekte `np.linalg.eigvalsh(B.toarray())` kullan. En küçük ve en büyük özdeğeri, oranı, neden öyle bir sonuç beklediğini ve gözlemini tarihli bir notta sakla. Bunu arşivlenmiş çalışmadan ayrı tut.
