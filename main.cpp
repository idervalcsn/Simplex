#include "mpsReader.h"
#include "simplex.h"

#include <chrono>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <string>

int main(int argc, char **argv)
{
    if (argc < 2)
    {
        cerr << "uso: " << argv[0] << " arquivo.mps [refactor] [verbose_period] [max_iters]" << endl;
        return 1;
    }
    string filename = argv[1];
    int refactor = argc >= 3 ? atoi(argv[2]) : 50;
    int verbose  = argc >= 4 ? atoi(argv[3]) : 500;
    int max_iters = argc >= 5 ? atoi(argv[4]) : 100000;

    cout << fixed << setprecision(6);

    auto t0 = chrono::steady_clock::now();
    MpsProblem p = readMps(filename);
    auto t1 = chrono::steady_clock::now();

    int m = (int)p.A.rows();
    int n = m ? (int)p.A.cols() : 0;

    cout << "Lido: " << p.name << endl;
    cout << "  m = " << m << " linhas" << endl;
    cout << "  n = " << n << " colunas (" << p.n_original_vars << " originais antes de slacks/UBs)" << endl;
    cout << "  obj_shift = " << p.obj_shift << endl;
    cout << "  tempo de leitura: "
         << chrono::duration<double>(t1 - t0).count() << "s" << endl;

    auto t2 = chrono::steady_clock::now();
    Result r = solve(p.c, p.A, p.b, max_iters, refactor);
    auto t3 = chrono::steady_clock::now();

    cout << endl;
    cout << "Status: " << r.status << endl;
    cout << "Objetivo (sem shift): " << r.obj << endl;
    cout << "Objetivo (final):     " << r.obj + p.obj_shift << endl;
    cout << "Iterações fase 2: " << r.iters << endl;
    cout << "Tempo solve: "
         << chrono::duration<double>(t3 - t2).count() << "s" << endl;

    return 0;
}
