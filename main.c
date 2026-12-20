#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <ctype.h>

// Yapi tanimi
typedef struct {
    double *x;
    double *y;
    int n;
} VeriSeti;

// Fonksiyonlar
void bosluklariTemizle(char *dest, const char *src);
double ifadeyiDegerlendir(char **expr, double x);
double terimDegerlendir(char **expr, double x);
double faktorDegerlendir(char **expr, double x);
double atomDegerlendir(char **expr, double x);
double temelLogHesapla(double taban, double deger);
double denklemDegerlendir(char *ifade, double deger);
void bisectionYontemi();
void regulaFalsiYontemi();
void newtonRaphsonYontemi();
void matrisTersiniBulmaIslemi();
void cholesky();
void gaussSeidelIslemi();
void sayisalTurevIslemi();
void simpsonYontemi();
void trapezYontemi();
void interpolasyonIslemi();
void menu();
double ileriFark(char *ifade, double deger, double h);
double geriFark(char *ifade, double deger, double h);
double merkeziFark(char *ifade, double deger, double h);
double sayisalTurev(char *ifade, double xDegeri, double h, int turevTuru);
double gregoryNewtonInterpolasyon(VeriSeti veri, double *ileri_fark, double x);
void gaussEliminasyon(double **matris, double *sonuc, double *cozum, int n);
double** matrisOlustur(int n);
void matrisSerbestBirak(double **matris, int n);
void matrisVeSonucAl(double **matris, double *sonuc, int n);
void matrisAl(double **matris, int n);
void matrisYazdir(double **matris, int n);
void matrisTersi(double **matris, double **ters, int n);
void vektorYazdir(double *vektor, int n);
void gaussSeidel(double **matris, double *sonuc, double *cozum, int n, int iterasyon, double tol);
void veriSetiOlustur(VeriSeti *veri, int n);
void veriSetiSerbestBirak(VeriSeti *veri);
void ileriFarkHesapla(double *ileri_fark, VeriSeti veri);

int main() {
    menu();
    return 0;
}

// Fonksiyon tanimlari
double atomDegerlendir(char **expr, double x) {
    double deger = 0;
    while (**expr == ' ') (*expr)++;  // Bosluklari atla

    if (**expr == '(') {  // Parantez ici ifadeyi degerlendir
        (*expr)++;
        deger = ifadeyiDegerlendir(expr, x);
        if (**expr == ')') (*expr)++;
    } else if (isdigit(**expr) || **expr == '.') {  // Sayisal degerleri isle
        deger = strtod(*expr, expr);
    } else if (strncmp(*expr, "arcsin", 6) == 0) {
        *expr += 6; deger = asin(ifadeyiDegerlendir(expr, x));
    } else if (strncmp(*expr, "arccos", 6) == 0) {
        *expr += 6; deger = acos(ifadeyiDegerlendir(expr, x));
    } else if (strncmp(*expr, "arctan", 6) == 0) {
        *expr += 6; deger = atan(ifadeyiDegerlendir(expr, x));
    } else if (strncmp(*expr, "sin", 3) == 0) {
        *expr += 3; deger = sin(ifadeyiDegerlendir(expr, x) * M_PI / 180.0);
    } else if (strncmp(*expr, "cos", 3) == 0) {
        *expr += 3; deger = cos(ifadeyiDegerlendir(expr, x) * M_PI / 180.0);
    } else if (strncmp(*expr, "tan", 3) == 0) {
        *expr += 3; deger = tan(ifadeyiDegerlendir(expr, x) * M_PI / 180.0);
    } else if (strncmp(*expr, "cot", 3) == 0) {
        *expr += 3; deger = 1 / tan(ifadeyiDegerlendir(expr, x) * M_PI / 180.0);
    } else if (strncmp(*expr, "sec", 3) == 0) {
        *expr += 3; deger = 1 / cos(ifadeyiDegerlendir(expr, x) * M_PI / 180.0);
    } else if (strncmp(*expr, "csc", 3) == 0) {
        *expr += 3; deger = 1 / sin(ifadeyiDegerlendir(expr, x) * M_PI / 180.0);
    } else if (strncmp(*expr, "log_", 4) == 0) {
        *expr += 4;
        double base = ifadeyiDegerlendir(expr, x);
        deger = temelLogHesapla(base, ifadeyiDegerlendir(expr, x));
    } else if (strncmp(*expr, "ln", 2) == 0) {
        *expr += 2; deger = log(ifadeyiDegerlendir(expr, x));
    } else if (**expr == 'e') {
        (*expr)++; deger = M_E;
    } else if (**expr == 'x' || **expr == 'X') {
        (*expr)++; deger = x;  // x degiskenini degerlendir
    } else {
        printf("Beklenmeyen karakter: %c\n", **expr);
        exit(1);
    }
    return deger;
}

// Faktorleri isleyen fonksiyon (Us alma)
double faktorDegerlendir(char **expr, double x) {
    double deger = atomDegerlendir(expr, x);
    while (**expr == '^') {  // Us islemi
        (*expr)++;
        deger = pow(deger, atomDegerlendir(expr, x));
    }
    return deger;
}

// Terimleri isleyen fonksiyon (Carpma ve bolme)
double terimDegerlendir(char **expr, double x) {
    double deger = faktorDegerlendir(expr, x);
    while (**expr == '*' || **expr == '/') {
        char op = **expr;
        (*expr)++;
        double sonrakiDeger = faktorDegerlendir(expr, x);
        if (op == '*') deger *= sonrakiDeger;
        else deger /= sonrakiDeger;
    }
    return deger;
}

// Ifadeleri degerlendiren ana fonksiyon (Toplama ve Cýkarma)
double ifadeyiDegerlendir(char **expr, double x) {
    double deger = terimDegerlendir(expr, x);
    while (**expr == '+' || **expr == '-') {
        char op = **expr;
        (*expr)++;
        double sonrakiDeger = terimDegerlendir(expr, x);
        if (op == '+') deger += sonrakiDeger;
        else deger -= sonrakiDeger;
    }
    return deger;
}

// Kullanicidan gelen ifadeyi degerlendiren fonksiyon
double denklemDegerlendir(char *ifade, double deger) {
    char *ptr = ifade;
    char temizIfade[1024];
    bosluklariTemizle(temizIfade, ifade);
    ptr = temizIfade;
    return ifadeyiDegerlendir(&ptr, deger);
}

// Bosluklari temizleyen yardimci fonksiyon
void bosluklariTemizle(char *dest, const char *src) {
    while (*src) {
        if (*src != ' ') {
            *dest++ = *src;
        }
        src++;
    }
    *dest = '\0';
}

// Temel logaritma hesaplama fonksiyonu
double temelLogHesapla(double taban, double deger) {
    return log(deger) / log(taban);
}

// Bisection yontemi uygulayan fonksiyon
void bisectionYontemi() {
    char ifade[1024];
    double a, b, tolerans, fa, fb, c, fc;
    int iterasyon;

    printf("Denklemi giriniz: ");
    fgets(ifade, sizeof(ifade), stdin);
    ifade[strcspn(ifade, "\n")] = 0;  // Newline karakterini temizle

    printf("Araligin baslangic degeri a: ");
    scanf("%lf", &a);
    while((getchar()) != '\n');
    printf("Araligin bitis degeri b: ");
    scanf("%lf", &b);
    while((getchar()) != '\n');
    printf("Tolerans (epsilon) degeri: ");
    scanf("%lf", &tolerans);
    while((getchar()) != '\n');
    printf("Maksimum iterasyon sayisi: ");
    scanf("%d", &iterasyon);
    while((getchar()) != '\n');

    fa = denklemDegerlendir(ifade, a);
    fb = denklemDegerlendir(ifade, b);

    printf("fa: %f fb: %f\n", fa, fb);

    if (fa * fb > 0) {
        printf("Verilen aralikta kok yok veya kok tekil olmayabilir.\n");
        return;
    }

    int i;
    for (i = 0; i < iterasyon; i++) {
        c = (a + b) / 2.0;
        fc = denklemDegerlendir(ifade, c);

        if (fc == 0 || (b - a) / 2.0 < tolerans) {
            printf("Kok bulundu: x = %.12f\n", c);
            return;
        }

        if (fa * fc <= 0) {
            b = c;
            fb = fc;
        } else {
            a = c;
            fa = fc;
        }

        printf("Iterasyon %d: c = %.12f, f(c) = %.12f\n", i+1, c, fc);
    }

    printf("Kok yaklasik olarak: x = %.12f\n", (a + b) / 2.0);
}

// Regula-Falsi yontemi uygulayan fonksiyon
void regulaFalsiYontemi() {
    char ifade[1024];
    double a, b, tolerans, fa, fb, c, fc, hata;
    int iterasyon;

    printf("Denklemi giriniz: ");
    fgets(ifade, sizeof(ifade), stdin);
    ifade[strcspn(ifade, "\n")] = 0;  // Newline karakterini temizle

    printf("Araligin baslangic degeri a: ");
    scanf("%lf", &a);
    while((getchar()) != '\n');
    printf("Araligin bitis degeri b: ");
    scanf("%lf", &b);
    while((getchar()) != '\n');
    printf("Tolerans (epsilon) degeri: ");
    scanf("%lf", &tolerans);
    while((getchar()) != '\n');
    printf("Maksimum iterasyon sayisi: ");
    scanf("%d", &iterasyon);
    while((getchar()) != '\n');

    fa = denklemDegerlendir(ifade, a);
    fb = denklemDegerlendir(ifade, b);

    if (fa * fb > 0) {
        printf("Verilen aralikta kok yok veya kok tekil olmayabilir.\n");
        return;
    }

    int i;
    for (i = 0; i < iterasyon; i++) {
        c = a - fa * (b - a) / (fb - fa);  // Kok tahmini
        fc = denklemDegerlendir(ifade, c);

        if (fc == 0 || fabs(fc) < tolerans) {
            printf("Kok bulundu: x = %.12f\n", c);
            return;
        }

        // Kokun konumunu guncelle
        if (fa * fc <= 0) {
            b = c;
            fb = fc;
        } else {
            a = c;
            fa = fc;
        }
        hata = fabs(b - a);  // Hata hesaplama

        printf("Iterasyon %d: c = %.12f, f(c) = %.12f\n", i+1, c, fc);
    }

    printf("Kok yaklasik olarak: x = %.12f\n", c);
}

// Sayisal turev hesaplama fonksiyonlari
double ileriFark(char *ifade, double deger, double h) {
    return (denklemDegerlendir(ifade, deger + h) - denklemDegerlendir(ifade, deger)) / h;
}

double geriFark(char *ifade, double deger, double h) {
    return (denklemDegerlendir(ifade, deger) - denklemDegerlendir(ifade, deger - h)) / h;
}

double merkeziFark(char *ifade, double deger, double h) {
    return (denklemDegerlendir(ifade, deger + h) - denklemDegerlendir(ifade, deger - h)) / (2 * h);
}

// Turev turu secimine gore sayisal turevi hesaplayan fonksiyon
double sayisalTurev(char *ifade, double xDegeri, double h, int turevTuru) {
    switch (turevTuru) {
        case 1:
            return ileriFark(ifade, xDegeri, h);
        case 2:
            return geriFark(ifade, xDegeri, h);
        case 3:
            return merkeziFark(ifade, xDegeri, h);
        default:
            fprintf(stderr, "Gecersiz turev turu secimi.\n");
            exit(1);
    }
}

// Newton-Raphson yontemi uygulayan fonksiyon
void newtonRaphsonYontemi() {
    char ifade[1024];
    double tahminiDeger, tolerans, h = 1e-6; // h, turev icin kullanilan kucuk deger
    int turevTuru, iterasyon;

    printf("Denklemi giriniz: ");
    fgets(ifade, sizeof(ifade), stdin);
    ifade[strcspn(ifade, "\n")] = 0;  // Newline karakterini temizle

    printf("Baslangic tahmini: ");
    scanf("%lf", &tahminiDeger);
    while((getchar()) != '\n');
    printf("Tolerans (epsilon) degeri: ");
    scanf("%lf", &tolerans);
    while((getchar()) != '\n');
    printf("Turev tipini seciniz (1: Ileri, 2: Geri, 3: Merkezi): ");
    scanf("%d", &turevTuru);
    while((getchar()) != '\n');
    printf("Maksimum iterasyon sayisi: ");
    scanf("%d", &iterasyon);
    while((getchar()) != '\n');

    double hata;
    int i;
    for (i = 0; i < iterasyon; i++) {
        double fonksiyonDegeri = denklemDegerlendir(ifade, tahminiDeger);
        double turevDegeri = sayisalTurev(ifade, tahminiDeger, h, turevTuru);

        if (fabs(turevDegeri) < 1e-10) {  // Turev sifira cok yakinsa dur
            printf("Turev sifira cok yakin, cozum bulunamiyor.\n");
            return;
        }

        double oncekiDeger = tahminiDeger;
        tahminiDeger = tahminiDeger - fonksiyonDegeri / turevDegeri;  // Newton-Raphson formulu
        hata = fabs(tahminiDeger - oncekiDeger);

        printf("Iterasyon %d: tahmini kok = %.12f\n", i+1, tahminiDeger);

        if (hata < tolerans) {
            break;
        }
    }

    printf("Yaklasik kok: %.12f\n", tahminiDeger);
}

// Simpson yontemi uygulayan fonksiyon
void simpsonYontemi() {
    char ifade[1024];
    double a, b;

    printf("Denklemi giriniz: ");
    fgets(ifade, sizeof(ifade), stdin);
    ifade[strcspn(ifade, "\n")] = 0;  // Newline karakterini temizle

    printf("Integral araliginin baslangic degeri a: ");
    scanf("%lf", &a);
    while((getchar()) != '\n');

    printf("Integral araliginin bitis degeri b: ");
    scanf("%lf", &b);
    while((getchar()) != '\n');

    // Simpson 1/3 kuralý (iki eþit parçaya bölerek)
    double h_13 = (b - a) / 2.0;
    double fa_13 = denklemDegerlendir(ifade, a);
    double fm_13 = denklemDegerlendir(ifade, a + h_13);
    double fb_13 = denklemDegerlendir(ifade, b);
    double sonuc_13 = (h_13 / 3.0) * (fa_13 + 4.0 * fm_13 + fb_13);

    // Simpson 3/8 kuralý (üçe eþit parçaya bölerek)
    double h_38 = (b - a) / 3.0;
    double fa_38 = denklemDegerlendir(ifade, a);
    double f1_38 = denklemDegerlendir(ifade, a + h_38);
    double f2_38 = denklemDegerlendir(ifade, a + 2.0 * h_38);
    double fb_38 = denklemDegerlendir(ifade, b);
    double sonuc_38 = (3.0 * h_38 / 8.0) * (fa_38 + 3.0 * f1_38 + 3.0 * f2_38 + fb_38);

    printf("Simpson 1/3 kuralina gore integral: %.12f\n", sonuc_13);
    printf("Simpson 3/8 kuralina gore integral: %.12f\n", sonuc_38);
}

// Trapez yontemi uygulayan fonksiyon
void trapezYontemi() {
    char ifade[1024];
    double a, b;

    printf("Denklemi giriniz: ");
    fgets(ifade, sizeof(ifade), stdin);
    ifade[strcspn(ifade, "\n")] = 0;  // Newline karakterini temizle

    printf("Integral araliginin baslangic degeri a: ");
    scanf("%lf", &a);
    while((getchar()) != '\n');
    printf("Integral araliginin bitis degeri b: ");
    scanf("%lf", &b);
    while((getchar()) != '\n');

    double fa = denklemDegerlendir(ifade, a);
    double fb = denklemDegerlendir(ifade, b);
    double h = b - a;
    double sonuc = (h / 2.0) * (fa + fb);

    printf("Integralin yaklasik degeri: %.12f\n", sonuc);
}

// Veri setini olusturur
void veriSetiOlustur(VeriSeti *veri, int n) {
    veri->x = (double *)malloc(n * sizeof(double));
    veri->y = (double *)malloc(n * sizeof(double));
    veri->n = n;
}

// Veri setini serbest birakir
void veriSetiSerbestBirak(VeriSeti *veri) {
    free(veri->x);
    free(veri->y);
}

// Ileri fark tablosunu hesaplar
void ileriFarkHesapla(double *ileri_fark, VeriSeti veri) {
    int i, j;
    int n = veri.n;
    for (i = 0; i < n; i++) {
        ileri_fark[i] = veri.y[i];
    }
    for (i = 1; i < n; i++) {
        for (j = n - 1; j >= i; j--) {
            ileri_fark[j] = (ileri_fark[j] - ileri_fark[j - 1]);
        }
    }
}

// Gregory-Newton interpolasyonunu hesaplar
double gregoryNewtonInterpolasyon(VeriSeti veri, double *ileri_fark, double x) {
    double sonuc = ileri_fark[0];
    double carpim_terimi = 1.0;
    double h = veri.x[1] - veri.x[0];
    double p = (x - veri.x[0]) / h;
    int i;

    for (i = 1; i < veri.n; i++) {
        carpim_terimi *= (p - (i - 1)) / i;
        sonuc += carpim_terimi * ileri_fark[i];
    }

    return sonuc;
}

// Gregory-Newton interpolasyonu islemi
void interpolasyonIslemi() {
    int n;
    double x;

    // Kullanicidan veri sayisini al
    printf("Veri noktalarinin sayisini girin: ");
    scanf("%d", &n);
    while((getchar()) != '\n');

    // Veri setini olustur
    VeriSeti veri;
    veriSetiOlustur(&veri, n);

    // Kullanicidan veri noktalarini al
    printf("x ve y degerlerini girin:\n");
    int i;
    for (i = 0; i < n; i++) {
        printf("x[%d]: ", i);
        scanf("%lf", &veri.x[i]);
        while((getchar()) != '\n');
        printf("y[%d]: ", i);
        scanf("%lf", &veri.y[i]);
        while((getchar()) != '\n');
    }

    // Ileri fark tablosunu hesapla
    double *ileri_fark = (double *)malloc(n * sizeof(double));
    ileriFarkHesapla(ileri_fark, veri);

    // Kullanicidan interpolasyon yapilacak noktayi al
    printf("Interpolasyon yapilacak noktayi girin: ");
    scanf("%lf", &x);
    while((getchar()) != '\n');

    // Gregory-Newton interpolasyonunu gerçeklestir
    double sonuc = gregoryNewtonInterpolasyon(veri, ileri_fark, x);
    printf("Interpolasyon sonucu: %lf\n", sonuc);

    // Belleyi serbest birak
    free(ileri_fark);
    veriSetiSerbestBirak(&veri);
}

// Cholesky (ALU) Yontemi 
// Matris ve vektörleri çözecek fonksiyonlar
void choleskyAyristirmasi(double **A, double **L, int n);
void ileriDegistirme(double **L, double *b, double *y, int n);
void geriDegistirme(double **L, double *y, double *x, int n);

void cholesky() {
    int n, i, j;

    printf("Denklem sayisi (satir sayisi): ");
    scanf("%d", &n);

    // Dinamik genisletilmis matris (n x (n+1))
    double **augMat = (double**)malloc(n * sizeof(double*));
    for (i = 0; i < n; i++)
        augMat[i] = (double*)malloc((n + 1) * sizeof(double));

    // L matrisi icin yer ayýrma
    double **L = (double**)malloc(n * sizeof(double*));
    for (i = 0; i < n; i++)
        L[i] = (double*)calloc(n, sizeof(double)); // sifirla

    // Vektorler
    double *b = (double*)malloc(n * sizeof(double)); // sonuc vektoru (son sutun)
    double *y = (double*)malloc(n * sizeof(double)); // ara sonuc
    double *x = (double*)malloc(n * sizeof(double)); // cozumler

    // Genisletilmis matrisi kullanicidan al
    printf("Matrisin katsayilarini ve sonuc vektorunu girin (her satir %d eleman):\n", n + 1);
    for (i = 0; i < n; i++) {
        for (j = 0; j < n + 1; j++) {
            printf("AugMat[%d][%d]: ", i, j);
            scanf("%lf", &augMat[i][j]);
        }
    }

    // A matrisini olustur, b vektörüne kopyala
    double **A = (double**)malloc(n * sizeof(double*));
    for (i = 0; i < n; i++) {
        A[i] = (double*)malloc(n * sizeof(double));
        for (j = 0; j < n; j++)
            A[i][j] = augMat[i][j];
        b[i] = augMat[i][n];
    }

    // Cholesky ayrýstýrmasýný yap
    choleskyAyristirmasi(A, L, n);

    // Ly = b coz (ileri yerine koyma)
    ileriDegistirme(L, b, y, n);

    // (L^T)x = y coz (geri yerine koyma)
    geriDegistirme(L, y, x, n);

    // Sonuçlarý yazdýr
    printf("\nCozumler (x vektoru):\n");
    for (i = 0; i < n; i++)
        printf("x[%d] = %lf\n", i, x[i]);

    // Bellek temizliði
    for (i = 0; i < n; i++) {
        free(augMat[i]);
        free(A[i]);
        free(L[i]);
    }
    free(augMat);
    free(A);
    free(L);
    free(b);
    free(y);
    free(x);
}

// Cholesky ayrýstýrma fonksiyonu
void choleskyAyristirmasi(double **A, double **L, int n) {
    int i, j, k;

    for (i = 0; i < n; i++) {
        for (j = 0; j <= i; j++) {
            double sum = 0;

            for (k = 0; k < j; k++)
                sum += L[i][k] * L[j][k];

            if (i == j) {
                double val = A[i][i] - sum;
                if (val <= 0) {
                    printf("Hata: Matris pozitif tanimli degil!\n");
                    exit(1);
                }
                L[i][j] = sqrt(val);
            }
            else {
                L[i][j] = (A[i][j] - sum) / L[j][j];
            }
        }
    }
}

// Ýleri yerine koyma (Ly = b)
void ileriDegistirme(double **L, double *b, double *y, int n) {
    int i, j;
    for (i = 0; i < n; i++) {
        double sum = 0;
        for (j = 0; j < i; j++) {
            sum += L[i][j] * y[j];
        }
        y[i] = (b[i] - sum) / L[i][i];
    }
}

// Geri yerine koyma ((L^T)x = y)
void geriDegistirme(double **L, double *y, double *x, int n) {
    int i, j;
    for (i = n - 1; i >= 0; i--) {
        double sum = 0;
        for (j = i + 1; j < n; j++) {
            sum += L[j][i] * x[j];
        }
        x[i] = (y[i] - sum) / L[i][i];
    }
}

// Gauss eliminasyon fonksiyonu
void gaussEliminasyon(double **matris, double *sonuc, double *cozum, int n) {
    int i, j, k;
    double oran;

    // Ust ucgen matris olusturma
    for (i = 0; i < n; i++) {
        for (j = i + 1; j < n; j++) {
            if (matris[i][i] == 0) {
                printf("Sifira bolme hatasi!\n");
                exit(1);
            }
            oran = matris[j][i] / matris[i][i];
            for (k = 0; k < n; k++) {
                matris[j][k] -= oran * matris[i][k];
            }
            sonuc[j] -= oran * sonuc[i];
        }
    }

    // Geri yerine koyma islemi
    for (i = n - 1; i >= 0; i--) {
        cozum[i] = sonuc[i];
        for (j = i + 1; j < n; j++) {
            cozum[i] -= matris[i][j] * cozum[j];
        }
        cozum[i] /= matris[i][i];
    }
}

// Matris olusturma fonksiyonu
double** matrisOlustur(int n) {
    int i;
    double **matris = (double **)malloc(n * sizeof(double *));
    for (i = 0; i < n; i++) {
        matris[i] = (double *)malloc(n * sizeof(double));
    }
    return matris;
}

// Matris serbest birakma fonksiyonu
void matrisSerbestBirak(double **matris, int n) {
    int i;
    for (i = 0; i < n; i++) {
        free(matris[i]);
    }
    free(matris);
}

// Matris ve sonuc vektorunu kullanicidan alma fonksiyonu
void matrisVeSonucAl(double **matris, double *sonuc, int n) {
    printf("Matrisin elemanlarini girin:\n");
    int i, j;
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            printf("matris[%d][%d]: ", i, j);
            scanf("%lf", &matris[i][j]);
            while((getchar()) != '\n');
        }
    }

    printf("Sonuc vektorunun elemanlarini girin:\n");
    for (i = 0; i < n; i++) {
        printf("sonuc[%d]: ", i);
        scanf("%lf", &sonuc[i]);
        while((getchar()) != '\n');
    }
}

// Kullanicidan NxN boyutunda matris alma fonksiyonu
void matrisAl(double **matris, int n) {
    printf("Matrisin elemanlarini girin:\n");
    int i, j;
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            printf("matris[%d][%d]: ", i, j);
            scanf("%lf", &matris[i][j]);
            while((getchar()) != '\n');
        }
    }
}

// NxN boyutunda matris yazdirma fonksiyonu
void matrisYazdir(double **matris, int n) {
    int i, j;
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            printf("%lf ", matris[i][j]);
        }
        printf("\n");
    }
}

// NxN boyutunda matrisin tersini hesaplama fonksiyonu
void matrisTersi(double **matris, double **ters, int n) {
    int i, j, k;
    double oran;

    // Birim matrisi ters matrise kopyala
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            ters[i][j] = (i == j) ? 1.0 : 0.0;
        }
    }

    // Gauss-Jordan eliminasyonu
    for (i = 0; i < n; i++) {
        if (matris[i][i] == 0.0) {
            printf("Sifira bolme hatasi!\n");
            exit(1);
        }
        for (j = 0; j < n; j++) {
            if (i != j) {
                oran = matris[j][i] / matris[i][i];
                for (k = 0; k < n; k++) {
                    matris[j][k] -= oran * matris[i][k];
                    ters[j][k] -= oran * ters[i][k];
                }
            }
        }
    }

    // Satirlari normallestir
    for (i = 0; i < n; i++) {
        oran = matris[i][i];
        for (j = 0; j < n; j++) {
            matris[i][j] /= oran;
            ters[i][j] /= oran;
        }
    }
}

// Matris tersini bulma islemi
void matrisTersiniBulmaIslemi() {
    int n;

    // Kullanicidan matris boyutunu al
    printf("Matris boyutunu girin: ");
    scanf("%d", &n);
    while((getchar()) != '\n');

    // Matris ve tersini olustur
    double **matris = matrisOlustur(n);
    double **ters = matrisOlustur(n);

    // Kullanicidan matris elemanlarini al
    matrisAl(matris, n);

    // Matrisin tersini hesapla
    matrisTersi(matris, ters, n);

    // Ters matrisi ekrana yazdir
    printf("Ters matris:\n");
    matrisYazdir(ters, n);

    // Belleyi serbest birak
    matrisSerbestBirak(matris, n);
    matrisSerbestBirak(ters, n);
}

// Cozum vektorunu yazdirma fonksiyonu
void vektorYazdir(double *vektor, int n) {
    int i;
    for (i = 0; i < n; i++) {
        printf("%lf\n", vektor[i]);
    }
}

// Gauss-Seidel yontemi islemi
void gaussSeidelIslemi() {
    int n, iterasyon;
    double tol;

    // Kullanicidan matris boyutunu al
    printf("Matris boyutunu girin: ");
    scanf("%d", &n);
    while((getchar()) != '\n');

    // Matris ve sonuc vektorunu olustur
    double **matris = matrisOlustur(n);
    double *sonuc = (double *)malloc(n * sizeof(double));
    double *cozum = (double *)malloc(n * sizeof(double));

    // Kullanicidan matris ve sonuc vektorunu al
    matrisVeSonucAl(matris, sonuc, n);

    // Kullanicidan maksimum iterasyon sayisi ve tolerans degerini al
    printf("Maksimum iterasyon sayisini girin: ");
    scanf("%d", &iterasyon);
    while((getchar()) != '\n');
    printf("Tolerans degerini girin: ");
    scanf("%lf", &tol);
    while((getchar()) != '\n');

    // Gauss-Seidel yontemi ile denklemleri coz
    gaussSeidel(matris, sonuc, cozum, n, iterasyon, tol);

    // Cozumu ekrana yazdir
    printf("Cozum vektoru:\n");
    vektorYazdir(cozum, n);

    // Belleyi serbest birak
    matrisSerbestBirak(matris, n);
    free(sonuc);
    free(cozum);
}

// Gauss-Seidel yontemi
void gaussSeidel(double **matris, double *sonuc, double *cozum, int n, int iterasyon, double tol) {
    double *onceki = (double *)malloc(n * sizeof(double));
    int i, j, iter;
    double hata;

    // Baslangýc degerini 0 olarak ata
    for (i = 0; i < n; i++) {
        cozum[i] = 0.0;
    }

    for (iter = 0; iter < iterasyon; iter++) {
        for (i = 0; i < n; i++) {
            onceki[i] = cozum[i];
        }

        for (i = 0; i < n; i++) {
            double sum = sonuc[i];
            for (j = 0; j < n; j++) {
                if (j != i) {
                    sum -= matris[i][j] * cozum[j];
                }
            }
            cozum[i] = sum / matris[i][i];
        }

        // Hata hesapla
        hata = 0.0;
        for (i = 0; i < n; i++) {
            hata += fabs(cozum[i] - onceki[i]);
        }

        // Hata toleransin altina duserse donguden cik
        if (hata < tol) {
            break;
        }
    }

    free(onceki);
}

void sayisalTurevIslemi() {
    char ifade[1024];
    double xDegeri, h;

    printf("Denklemi giriniz: ");
    fgets(ifade, sizeof(ifade), stdin);
    ifade[strcspn(ifade, "\n")] = 0;  // Newline karakterini temizle

    printf("Turev alinacak x degeri: ");
    scanf("%lf", &xDegeri);
    while((getchar()) != '\n');

    printf("Kucuk degisim miktari h: ");
    scanf("%lf", &h);
    while((getchar()) != '\n');

    double ileriSonuc = ileriFark(ifade, xDegeri, h);
    double geriSonuc = geriFark(ifade, xDegeri, h);
    double merkeziSonuc = merkeziFark(ifade, xDegeri, h);

    printf("Ileri fark ile turev sonucu: %.12f\n", ileriSonuc);
    printf("Geri fark ile turev sonucu: %.12f\n", geriSonuc);
    printf("Merkezi fark ile turev sonucu: %.12f\n", merkeziSonuc);
}
void menu() {
    int secim;
    do {
        printf("\n*** Sayisal Yontemler ve Interpolasyon ***\n");
        printf("1. Bisection Yontemi\n");
        printf("2. Regula-Falsi Yontemi\n");
        printf("3. Newton-Raphson Yontemi\n");
        printf("4. NxN'lik Matrisin Tersi\n");
        printf("5. Cholesky (ALU) Yontemi\n");
        printf("6. Gauss-Seidel Yontemi\n");
        printf("7. Sayisal Turev\n");
        printf("8. Simpson Yontemi\n");
        printf("9. Trapez Yontemi\n");
        printf("10. Gregory-Newton Interpolasyonu\n");
        printf("0. Cikis\n");
        printf("Seciminizi yapiniz: ");
        scanf("%d", &secim);
        getchar();  // Yeni satir karakterini tuketmek icin

        switch (secim) {
            case 1:
                bisectionYontemi();
                break;
            case 2:
                regulaFalsiYontemi();
                break;
            case 3:
                newtonRaphsonYontemi();
                break;
            case 4:
                matrisTersiniBulmaIslemi();
                break;
            case 5:
                cholesky();
                break;
            case 6:
                gaussSeidelIslemi();
                break;
            case 7:
                sayisalTurevIslemi();
                break;
            case 8:
                simpsonYontemi();
                break;
            case 9:
                trapezYontemi();
                break;
            case 10:
                interpolasyonIslemi();
                break;
            case 0:
                printf("Programdan cikiliyor.\n");
                break;
            default:
                printf("Gecersiz secim! Lutfen tekrar deneyin.\n");
                break;
        }
    } while (secim != 0);
}
