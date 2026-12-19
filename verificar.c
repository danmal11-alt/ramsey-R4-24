/*
 * Verificador independiente (C + OpenMP) de cotas de Ramsey.
 *
 * Lee una matriz de adyacencia 0/1 (un renglon por vertice) y comprueba de forma exhaustiva:
 *   - que G no tiene clique de tamano r
 *   - que G no tiene conjunto independiente de tamano s (clique de tamano s en el complemento)
 * Escrito desde cero, sin compartir codigo con herramientas/cliques.py.
 *
 * Metodo: los vertices se ordenan por degeneracion (se quita repetidamente el de menor grado).
 * Cada clique se cuenta desde su vertice de menor posicion v: se busca dentro de los vecinos
 * posteriores a v.  Rama y poda con cota de coloreo voraz (clases de color construidas con
 * bitsets).  Las ramas por v se reparten entre hilos (OpenMP).  Si se encuentra un clique se
 * imprime y se comprueba arista por arista.
 *
 * Uso: verificar matriz.txt r s
 * Salida: VALIDA ... o NO VALIDA con el contraejemplo.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <omp.h>

#define MAXN 1024
#define MAXW (MAXN / 64)

typedef uint64_t palabra;

static int n, W;
static unsigned char mat[MAXN][MAXN];
static int largo[MAXN];

typedef struct {
    palabra adj[MAXN][MAXW];   /* adyacencia en el orden nuevo */
    int orig[MAXN];            /* posicion nueva -> vertice original */
} Grafica;

static int bits(const palabra *x) {
    int c = 0;
    for (int w = 0; w < W; w++) c += __builtin_popcountll(x[w]);
    return c;
}

static void leer(const char *archivo) {
    FILE *f = fopen(archivo, "r");
    if (!f) { perror(archivo); exit(2); }
    static char linea[MAXN + 16];
    n = 0;
    while (fgets(linea, sizeof linea, f)) {
        int len = 0;
        for (char *p = linea; *p; p++) if (*p == '0' || *p == '1') len++;
        if (len == 0) continue;
        if (n >= MAXN) { fprintf(stderr, "demasiados vertices\n"); exit(2); }
        if (len > MAXN) { fprintf(stderr, "renglon demasiado largo\n"); exit(2); }
        int j = 0;
        for (char *p = linea; *p; p++) if (*p == '0' || *p == '1') mat[n][j++] = (unsigned char)(*p - '0');
        largo[n] = j;
        n++;
    }
    fclose(f);
    for (int i = 0; i < n; i++)
        if (largo[i] != n) { fprintf(stderr, "renglon %d mide %d, se esperaba %d\n", i, largo[i], n); exit(2); }
    for (int i = 0; i < n; i++) {
        if (mat[i][i]) { fprintf(stderr, "lazo en %d\n", i); exit(2); }
        for (int j = 0; j < n; j++)
            if (mat[i][j] != mat[j][i]) { fprintf(stderr, "no simetrica en %d,%d\n", i, j); exit(2); }
    }
    W = (n + 63) / 64;
}

/* construye la grafica (o su complemento) con orden de degeneracion */
static void construir(Grafica *g, int complemento) {
    static int deg[MAXN], quitado[MAXN], orden[MAXN], pos[MAXN];
    for (int i = 0; i < n; i++) {
        deg[i] = 0; quitado[i] = 0;
        for (int j = 0; j < n; j++)
            if (i != j && (mat[i][j] ^ (unsigned char)complemento)) deg[i]++;
    }
    for (int k = 0; k < n; k++) {
        int mejor = -1;
        for (int i = 0; i < n; i++)
            if (!quitado[i] && (mejor < 0 || deg[i] < deg[mejor])) mejor = i;
        quitado[mejor] = 1;
        orden[k] = mejor;
        for (int j = 0; j < n; j++)
            if (!quitado[j] && j != mejor && (mat[mejor][j] ^ (unsigned char)complemento)) deg[j]--;
    }
    /* el de menor grado queda al final: asi los primeros tienen pocos vecinos posteriores */
    for (int k = 0; k < n; k++) { g->orig[k] = orden[n - 1 - k]; pos[orden[n - 1 - k]] = k; }
    memset(g->adj, 0, sizeof g->adj);
    for (int a = 0; a < n; a++)
        for (int b = 0; b < n; b++)
            if (a != b && (mat[g->orig[a]][g->orig[b]] ^ (unsigned char)complemento))
                g->adj[a][b >> 6] |= (palabra)1 << (b & 63);
}

typedef struct {
    const Grafica *g;
    int k;                 /* tamano buscado */
    int clique[MAXN];
    long long nodos;
    volatile int *alto;    /* bandera global de "encontrado" */
} Busqueda;

/* devuelve 1 si encuentra clique de tamano k que extiende clique[0..prof-1] usando candidatos P */
static int expandir(Busqueda *b, palabra *P, int prof) {
    if (*b->alto) return 0;
    b->nodos++;
    int faltan = b->k - prof;
    if (faltan <= 0) return 1;
    if (bits(P) < faltan) return 0;
    /* coloreo voraz: lista de vertices con su color (no decreciente) */
    int vert[MAXN], col[MAXN], m = 0;
    palabra Q[MAXW], R[MAXW];
    memcpy(Q, P, sizeof(palabra) * W);
    int c = 0;
    for (;;) {
        int vacio = 1;
        for (int w = 0; w < W; w++) if (Q[w]) { vacio = 0; break; }
        if (vacio) break;
        c++;
        memcpy(R, Q, sizeof(palabra) * W);
        for (int w = 0; w < W; w++) {
            while (R[w]) {
                int t = __builtin_ctzll(R[w]);
                int v = w * 64 + t;
                palabra bit = (palabra)1 << t;
                R[w] &= ~bit;
                Q[w] &= ~bit;
                for (int u = 0; u < W; u++) R[u] &= ~b->g->adj[v][u];
                vert[m] = v; col[m] = c; m++;
            }
        }
    }
    palabra P2[MAXW], Pa[MAXW];
    memcpy(Pa, P, sizeof(palabra) * W);
    for (int i = m - 1; i >= 0; i--) {
        if (col[i] < faltan) return 0;   /* con a lo mas col[i] colores no alcanza */
        int v = vert[i];
        b->clique[prof] = v;
        int vacio = 1;
        for (int w = 0; w < W; w++) { P2[w] = Pa[w] & b->g->adj[v][w]; if (P2[w]) vacio = 0; }
        if (faltan == 1) return 1;
        if (!vacio && expandir(b, P2, prof + 1)) return 1;
        Pa[v >> 6] &= ~((palabra)1 << (v & 63));
    }
    return 0;
}

/* 1 si existe clique de tamano k; llena testigo con vertices originales */
static int existe_clique(const Grafica *g, int k, int *testigo, long long *nodos_total) {
    volatile int alto = 0;
    int hallado = 0;
    long long total = 0;
    #pragma omp parallel for schedule(dynamic, 1) reduction(+:total)
    for (int v = 0; v < n; v++) {
        if (alto) continue;
        Busqueda b;
        b.g = g; b.k = k; b.nodos = 0; b.alto = &alto;
        palabra P[MAXW];
        memset(P, 0, sizeof P);
        for (int w = 0; w < W; w++) P[w] = g->adj[v][w];
        for (int u = 0; u <= v; u++) P[u >> 6] &= ~((palabra)1 << (u & 63));  /* solo posteriores */
        b.clique[0] = v;
        int r = (k == 1) ? 1 : expandir(&b, P, 1);
        total += b.nodos;
        if (r) {
            #pragma omp critical
            {
                if (!hallado) {
                    hallado = 1;
                    for (int i = 0; i < k; i++) testigo[i] = g->orig[b.clique[i]];
                }
                alto = 1;
            }
        }
    }
    *nodos_total = total;
    return hallado;
}

static int comprobar(const int *t, int k, int complemento) {
    for (int i = 0; i < k; i++)
        for (int j = i + 1; j < k; j++) {
            if (t[i] == t[j]) return 0;
            if (!(mat[t[i]][t[j]] ^ (unsigned char)complemento)) return 0;
        }
    return 1;
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "uso: verificar matriz.txt r s\n"); return 2; }
    int r = atoi(argv[2]), s = atoi(argv[3]);
    leer(argv[1]);
    long long aristas = 0;
    for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) aristas += mat[i][j];
    printf("vertices=%d aristas=%lld hilos=%d\n", n, aristas, omp_get_max_threads());
    static Grafica g;
    int testigo[MAXN];
    long long nodos;
    double t0 = omp_get_wtime();
    construir(&g, 0);
    int hay_r = existe_clique(&g, r, testigo, &nodos);
    printf("clique de %d: %s (nodos=%lld, %.1fs)\n", r, hay_r ? "EXISTE" : "no existe", nodos, omp_get_wtime() - t0);
    if (hay_r) {
        printf("  testigo:"); for (int i = 0; i < r; i++) printf(" %d", testigo[i]);
        printf("  comprobado=%d\n", comprobar(testigo, r, 0));
    }
    t0 = omp_get_wtime();
    construir(&g, 1);
    int hay_s = existe_clique(&g, s, testigo, &nodos);
    printf("independiente de %d: %s (nodos=%lld, %.1fs)\n", s, hay_s ? "EXISTE" : "no existe", nodos, omp_get_wtime() - t0);
    if (hay_s) {
        printf("  testigo:"); for (int i = 0; i < s; i++) printf(" %d", testigo[i]);
        printf("  comprobado=%d\n", comprobar(testigo, s, 1));
    }
    if (!hay_r && !hay_s) printf("VALIDA: R(%d,%d) >= %d\n", r, s, n + 1);
    else printf("NO VALIDA\n");
    return (!hay_r && !hay_s) ? 0 : 1;
}
