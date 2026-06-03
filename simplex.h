#ifndef SIMPLEX_H
#define SIMPLEX_H

#include <eigen/Dense>

#include <string>
#include <vector>

using namespace std;

using Eigen::MatrixXd;
using Eigen::VectorXd;
using Eigen::PartialPivLU;

struct Result
{
    int status; //0 viavel, 1 inviavel
    VectorXd x;
    double obj = 0.0;
    vector<int> B;
    int iters = 0;
};

// classe que "gerencia" a matriz da base (BTRAN e FTRAN, guarda as etas, etc)
class BasisFactor
{

    private:
        //matriz eta: que coluna difere (d) e o vetor que entra (p)
        struct Eta{
            int p;
            VectorXd d;
        };

        const MatrixXd &A;
        vector<int> base;
        PartialPivLU<MatrixXd> lu;
        vector<Eta> etas; 
        int refactorPeriod;

        void refactorize();

        static void applyEtaInv(const Eta &e, VectorXd &v);

        static void applyEtaInvT(const Eta &e, VectorXd &v);

    public:
        BasisFactor(const MatrixXd &A, vector<int> base, int refactor = 50);

        VectorXd btran(VectorXd rhs) const;

        VectorXd ftran(VectorXd rhs) const;

        void update(int leavingRow, int entering, VectorXd d);

        int etaCount() const;
};

class Simplex
{
    private:
        // dados do problema: coeficientes, restrições, rhs, e dimensões
        VectorXd c;
        MatrixXd A;
        VectorXd b;
        int m, n;

        vector<int> B;
        vector<char> naBase;

        //vetores temporários reaproveitaveis
        VectorXd y; //duals
        VectorXd d; //direção das basicas
        VectorXd x_B; //valores atuais das basicas

        double eps;
        BasisFactor bf;

    public:
        Simplex(VectorXd c, MatrixXd A, VectorXd b, vector<int> B, 
            int refactor = 50, double eps = 1e-10);

            int chooseEnteringVar();
            int chooseLeavingRow(int entering);
            void updateBasis(int entering, int leavingRow);
            Result run(int maxIter = 10000);
};

Result solve(VectorXd c, MatrixXd A, VectorXd b,
             int maxIter = 10000, int refactor = 50, double eps = 1e-10);

#endif