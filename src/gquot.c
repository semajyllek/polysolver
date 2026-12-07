// Linear algebra in the quotient Q[x]/I of a zero-dimensional ideal, given its Gröbner basis: the monomials under the
// staircase (a basis of the quotient, D of them), normal forms as vectors of D rationals, and the minimal polynomial
// of an element u (the first power u^k that is a combination of the earlier ones, by incremental Gaussian
// elimination that keeps each row's combination of powers).
#include "gquot.h"
#include <stdlib.h>
#include <string.h>

// --- the staircase ---

static bool under(const GRing* r, const GBasis* g, const int* e) {
    for (int k = 0; k < g->n; k++) if (gp_divides(r, g->polys[k].t[0].e, e)) return false;
    return true;
}

static const GRing* sort_ring;

static int mono_asc(const void* a, const void* b) { return gp_mono_cmp(sort_ring, (const int*)a, (const int*)b); }

bool quotient_make(Quotient* q, const GRing* r, const GBasis* g, int max_dim) {
    *q = (Quotient){ r, g, 0, NULL };
    for (int v = 0; v < r->nvars; v++) {               // finitely many solutions: a pure power of each variable leads
        bool pure = false;
        for (int k = 0; k < g->n && !pure; k++) {
            const int* e = g->polys[k].t[0].e;
            pure = e[v] > 0;
            for (int w = 0; w < r->nvars && pure; w++) if (w != v && e[w]) pure = false;
        }
        if (!pure) return false;
    }
    int cap = 16;
    q->mono = malloc((size_t)cap * GB_MAX_VARS * sizeof(int));
    memset(q->mono, 0, GB_MAX_VARS * sizeof(int));
    q->dim = under(r, g, q->mono) ? 1 : 0;
    for (int i = 0; i < q->dim; i++)                    // breadth first: each monomial times each variable
        for (int v = 0; v < r->nvars; v++) {
            int e[GB_MAX_VARS];
            memcpy(e, q->mono + i * GB_MAX_VARS, sizeof e);
            e[v]++;
            if (!under(r, g, e)) continue;
            bool seen = false;
            for (int j = 0; j < q->dim && !seen; j++) seen = memcmp(q->mono + j * GB_MAX_VARS, e, sizeof e) == 0;
            if (seen) continue;
            if (q->dim == max_dim) { free(q->mono); q->mono = NULL; q->dim = -1; return false; }
            if (q->dim == cap) { cap *= 2; q->mono = realloc(q->mono, (size_t)cap * GB_MAX_VARS * sizeof(int)); }
            memcpy(q->mono + q->dim++ * GB_MAX_VARS, e, sizeof e);
        }
    sort_ring = r;
    qsort(q->mono, (size_t)q->dim, GB_MAX_VARS * sizeof(int), mono_asc);
    return true;
}

void quotient_free(Quotient* q) { free(q->mono); q->mono = NULL; }

// the index of a standard monomial (binary search in the ascending order); −1 when it is not one
static int index_of(const Quotient* q, const int* e) {
    int lo = 0, hi = q->dim - 1;
    while (lo <= hi) {
        int mid = (lo + hi) / 2, c = gp_mono_cmp(q->r, q->mono + mid * GB_MAX_VARS, e);
        if (c == 0) return mid;
        if (c < 0) lo = mid + 1; else hi = mid - 1;
    }
    return -1;
}

mpq_t* quotient_vector(const Quotient* q, const GPoly* nf) {
    mpq_t* v = malloc((size_t)q->dim * sizeof(mpq_t));
    for (int i = 0; i < q->dim; i++) mpq_init(v[i]);
    for (int k = 0; k < nf->n; k++) {
        int i = index_of(q, nf->t[k].e);
        if (i >= 0) mpq_set(v[i], nf->t[k].c);
    }
    return v;
}

void free_vector(mpq_t* v, int n) {
    for (int i = 0; i < n; i++) mpq_clear(v[i]);
    free(v);
}

GPoly quotient_multiply(const Quotient* q, const GPoly* a, const GPoly* b) {
    GPoly product = gp_zero(), zero = gp_zero();
    mpq_t minus;
    mpq_init(minus);
    for (int k = 0; k < a->n; k++) {                    // Σ c_k·m_k·b
        mpq_neg(minus, a->t[k].c);
        GPoly next = gp_combine(q->r, &product, b, minus, a->t[k].e);
        gp_free(&product);
        product = next;
    }
    mpq_clear(minus);
    (void)zero;
    GPoly nf = gp_normal_form(q->r, &product, q->g->polys, q->g->n);
    gp_free(&product);
    return nf;
}

// --- incremental elimination ---

// rows in echelon form (pivot entry 1), each with its combination of the powers u^0 .. u^(n−1)
void elimination_init(Elimination* e, int dim) {
    *e = (Elimination){ dim, 0, malloc((size_t)(dim + 1) * sizeof(mpq_t*)), malloc((size_t)(dim + 1) * sizeof(mpq_t*)),
                        malloc((size_t)(dim + 1) * sizeof(int)) };
}

void elimination_free(Elimination* e) {
    for (int k = 0; k < e->rows; k++) { free_vector(e->row[k], e->dim); free_vector(e->combo[k], e->dim + 1); }
    free(e->row); free(e->combo); free(e->pivot);
}

// v reduced by the rows: *combo receives −Σ w·combo_j plus whatever the caller set; v ends reduced
static void reduce_vector(const Elimination* e, mpq_t* v, mpq_t* combo) {
    mpq_t w, t;
    mpq_init(w); mpq_init(t);
    for (int k = 0; k < e->rows; k++) {
        int p = e->pivot[k];
        if (mpq_sgn(v[p]) == 0) continue;
        mpq_set(w, v[p]);
        for (int i = 0; i < e->dim; i++) if (mpq_sgn(e->row[k][i])) { mpq_mul(t, w, e->row[k][i]); mpq_sub(v[i], v[i], t); }
        for (int i = 0; i <= e->dim; i++) if (mpq_sgn(e->combo[k][i])) { mpq_mul(t, w, e->combo[k][i]); mpq_sub(combo[i], combo[i], t); }
    }
    mpq_clear(w); mpq_clear(t);
}

bool elimination_add(Elimination* e, mpq_t* v, int power, mpq_t** relation) {
    mpq_t* combo = malloc((size_t)(e->dim + 1) * sizeof(mpq_t));
    for (int i = 0; i <= e->dim; i++) mpq_init(combo[i]);
    mpq_set_ui(combo[power], 1, 1);
    reduce_vector(e, v, combo);
    int p = -1;
    for (int i = 0; i < e->dim && p < 0; i++) if (mpq_sgn(v[i])) p = i;
    if (p < 0) { *relation = combo; free_vector(v, e->dim); return true; }   // u^power = combination: a relation
    mpq_t inv;
    mpq_init(inv);
    mpq_inv(inv, v[p]);
    for (int i = 0; i < e->dim; i++) mpq_mul(v[i], v[i], inv);
    for (int i = 0; i <= e->dim; i++) mpq_mul(combo[i], combo[i], inv);
    mpq_clear(inv);
    e->row[e->rows] = v; e->combo[e->rows] = combo; e->pivot[e->rows++] = p;
    return false;
}

mpq_t* elimination_express(const Elimination* e, const mpq_t* v) {
    mpq_t* w = malloc((size_t)e->dim * sizeof(mpq_t)), *combo = malloc((size_t)(e->dim + 1) * sizeof(mpq_t));
    for (int i = 0; i < e->dim; i++) { mpq_init(w[i]); mpq_set(w[i], v[i]); }
    for (int i = 0; i <= e->dim; i++) mpq_init(combo[i]);
    reduce_vector(e, w, combo);                          // v − Σ w_j·row_j = 0 when v is in the span: v = −combo
    bool zero = true;
    for (int i = 0; i < e->dim && zero; i++) zero = mpq_sgn(w[i]) == 0;
    free_vector(w, e->dim);
    if (!zero) { free_vector(combo, e->dim + 1); return NULL; }
    for (int i = 0; i <= e->dim; i++) mpq_neg(combo[i], combo[i]);
    return combo;
}

// --- multiplication matrices ---

int quotient_one(const Quotient* q) {
    int zero[GB_MAX_VARS] = { 0 };
    return index_of(q, zero);
}

mpq_t* quotient_matrix(const Quotient* q, int v) {
    int d = q->dim;
    mpq_t* m = malloc((size_t)d * d * sizeof(mpq_t));
    for (int i = 0; i < d * d; i++) mpq_init(m[i]);
    mpq_t one;
    mpq_init(one);
    mpq_set_ui(one, 1, 1);
    for (int j = 0; j < d; j++) {                       // column j: x_v·b_j reduced
        GPoly b = gp_zero();
        int e[GB_MAX_VARS];
        memcpy(e, q->mono + j * GB_MAX_VARS, sizeof e);
        e[v]++;
        gp_append(&b, one, e, q->r->nvars);
        GPoly nf = gp_normal_form(q->r, &b, q->g->polys, q->g->n);
        for (int k = 0; k < nf.n; k++) {
            int i = index_of(q, nf.t[k].e);
            if (i >= 0) mpq_set(m[i * d + j], nf.t[k].c);
        }
        gp_free(&b); gp_free(&nf);
    }
    mpq_clear(one);
    return m;
}

void free_matrix(mpq_t* m, int dim) { free_vector(m, dim * dim); }

mpq_t* matrix_times(const mpq_t* m, const mpq_t* v, int dim) {
    mpq_t* out = malloc((size_t)dim * sizeof(mpq_t)), t;
    mpq_init(t);
    for (int i = 0; i < dim; i++) {
        mpq_init(out[i]);
        for (int j = 0; j < dim; j++) {
            if (!mpq_sgn(v[j]) || !mpq_sgn(m[i * dim + j])) continue;
            mpq_mul(t, m[i * dim + j], v[j]);
            mpq_add(out[i], out[i], t);
        }
    }
    mpq_clear(t);
    return out;
}
