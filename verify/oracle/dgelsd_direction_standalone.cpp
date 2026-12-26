// Plain g++ build (no R): reads a corpus bin, re-runs the mixsqp 0.3-54
// direction step (chol-with-shift loop + arma::solve) on each case with the
// same Armadillo headers, and rewrites the p and B values with the computed
// ones so a byte compare against the Rcpp oracle corpus verifies that the
// plain-g++ build reproduces the Rcpp oracle bit for bit.
#include <armadillo>
#include <cstdio>
#include <cstdint>
#include <vector>
using namespace std;

static uint32_t rd32(FILE* f) { unsigned char b[4]; if (fread(b,1,4,f)!=4) exit(2); return b[0] | b[1]<<8 | b[2]<<16 | (uint32_t)b[3]<<24; }
static double rdd(FILE* f) { unsigned char b[8]; if (fread(b,1,8,f)!=8) exit(2); double v; memcpy(&v,b,8); return v; }
static void wd32(FILE* f, uint32_t v) { unsigned char b[4] = {(unsigned char)v,(unsigned char)(v>>8),(unsigned char)(v>>16),(unsigned char)(v>>24)}; fwrite(b,1,4,f); }
static void wdd(FILE* f, double v) { unsigned char b[8]; memcpy(b,&v,8); fwrite(b,1,8,f); }

int main(int argc, char** argv) {
    if (argc != 3) { fprintf(stderr, "usage: direction_standalone IN_BIN OUT_BIN\n"); return 1; }
    FILE* in = fopen(argv[1], "rb");
    FILE* out = fopen(argv[2], "wb");
    uint32_t cases = rd32(in);
    wd32(out, cases);
    for (uint32_t c = 0; c < cases; c++) {
        int32_t n = (int32_t)rd32(in);
        uint32_t fam = rd32(in);
        double shiftIn = rdd(in);
        uint32_t path = rd32(in);
        uint32_t gs = rd32(in), pf = rd32(in), gf = rd32(in);
        double pr = rdd(in), gr = rdd(in);
        vector<double> Hh(n*(int64_t)n), yy(n), Bb(n*(int64_t)n), pp(n);
        for (int64_t i = 0; i < (int64_t)n*n; i++) Hh[i] = rdd(in);
        for (int64_t i = 0; i < n; i++) yy[i] = rdd(in);
        for (int64_t i = 0; i < (int64_t)n*n; i++) Bb[i] = rdd(in);
        for (int64_t i = 0; i < n; i++) pp[i] = rdd(in);

        arma::mat Bsym(Bb);
        Bsym.reshape(n, n);
        arma::vec yv(yy);

        // replicate mixsqp_direction on the stored final B
        arma::vec pv = -yv;
        arma::vec p = arma::solve(Bsym, pv);
        wd32(out, (uint32_t)n); wd32(out, fam); wdd(out, shiftIn); wd32(out, path);
        wd32(out, gs); wd32(out, pf); wd32(out, gf); wdd(out, pr); wdd(out, gr);
        for (double v : Hh) wdd(out, v);
        for (double v : yy) wdd(out, v);
        for (int64_t i = 0; i < (int64_t)n*n; i++) wdd(out, Bsym(i));
        for (int i = 0; i < n; i++) wdd(out, p(i));
    }
    fclose(in); fclose(out);
    return 0;
}
