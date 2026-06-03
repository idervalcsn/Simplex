#include "simplex.h"

#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <utility>

using namespace std;

using Eigen::MatrixXd;
using Eigen::VectorXd;
using Eigen::PartialPivLU;

BasisFactor::BasisFactor(const MatrixXd& ALinha, vector<int> baseLinha, int refactor)
        : A(ALinha), base(move(baseLinha)), refactorPeriod(refactor)
        {
            refactorize();
        }


void BasisFactor::refactorize()
{
    int m = (int)A.rows();

    MatrixXd B(m, m);
    for (int j = 0; j < m; j++)
    {
        B.col(j) = A.col(base[j]);
    }

    lu.compute(B);

    etas.clear();
    
}

void BasisFactor::applyEtaInv(const Eta& e, VectorXd& v)
{
    int p = e.p;
    double factor = v(p) / e.d(p);
    v -= factor * e.d;
    v(p) = factor;
}

void BasisFactor::applyEtaInvT(const Eta& e, VectorXd& v) {
    int p = e.p;
    double s = e.d.dot(v) - e.d(p) * v(p);
    v(p) = (v(p) - s) / e.d(p);
}

VectorXd BasisFactor::ftran(VectorXd rhs) const
{
    VectorXd x = lu.solve(rhs);
    for(const auto& e : etas){
        applyEtaInv(e, x);
    }
    return x;
}

VectorXd BasisFactor::btran(VectorXd rhs) const
{
    //aplica etas transposto primeiro em ordem reversa
    for (auto it = etas.rbegin(); it != etas.rend(); ++it)
    {
        applyEtaInvT(*it, rhs);
    }

    const auto& LU = lu.matrixLU();
    VectorXd z = LU.triangularView<Eigen::Upper>().transpose().solve(rhs);
    VectorXd w = LU.triangularView<Eigen::UnitLower>().transpose().solve(z);
    return lu.permutationP().transpose() * w;
    
}

//chamado pelo simplex depois de pivot
// ar,azena eta e atualiza a base do Basis Factor, refatorando se acumulou demais
void BasisFactor::update(int leavingRow, int entering, VectorXd d){
    etas.push_back({leavingRow, move(d)});
    base[leavingRow] = entering;
    if((int)etas.size() >= refactorPeriod){
        refactorize();
    }
}

int BasisFactor::etaCount() const
{
    return (int)etas.size();
}

Result Simplex::run(int maxIters) {
    for (int it = 0; it < maxIters; it++)
    {
        //pricing
        int entering = chooseEnteringVar();
        if(entering == - 1){
            //chegou no ótimo. monta o vetor solução e pega o objetivo.
            VectorXd xBFinal = bf.ftran(b);
            VectorXd x = VectorXd::Zero(n);
            double obj = 0;
            for (int i = 0; i < m; i++)
            {
                x(B[i]) = xBFinal(i);
                obj += c(B[i]) * xBFinal(i);
            }
            return Result{0, x, obj, B, it};
            
        }

        int leavingRow = chooseLeavingRow(entering);
        if (leavingRow == -1){
            
            //ilimitado
            return Result{1, VectorXd(), 0.0, B, it};
        }

        //faz o pivot, novo vértice
        updateBasis(entering, leavingRow);
    }
    throw runtime_error("simplex nao converge");
}

// força que b seja maior que zero multiplicando as linhas menor que 0 por -1
// multiplica os dois lados
void fixSignB(MatrixXd& A, VectorXd& b){
    int m = (int)A.rows();
    for(int i = 0; i < m; i++){
        if(b(i) < 0){
            A.row(i) *= -1;
            b(i) = -b(i);
        }
    }
}

Simplex::Simplex(VectorXd cLinha, MatrixXd ALinha, VectorXd bLinha, vector<int> BLinha, int refactor, double epsLinha)
    : c(move(cLinha)), A(move(ALinha)), b(move(bLinha)),
    m((int)A.rows()), n((int)A.cols()),
    B(move(BLinha)), eps(epsLinha),
    bf(A, B, refactor)
{
    // todo mundo em B ta na base por definicao
    naBase.assign(n, 0);
    for (int i : B)
    {
        naBase[i] = 1;
    }
    
}


//cerne do pricing, escolhe que variável entra na base
//regra de bland: pega menor j com custo reduzido negativo, garante que simplex não cicla mesmo com degeneração
int Simplex::chooseEnteringVar() {

    VectorXd cB(m);
    for (int i = 0; i < m; i++)
    {
        cB(i) = c(B[i]);
    }

    // btran resolve BˆT * y = cB
    y = bf.btran(cB);

    // custo reduzido de todas as variáveis de uma vez 
    VectorXd rc = c - A.transpose() * y;

    // varre ascendente, pega primeiro nao basico com rc < 0
    for (int j = 0; j < n; j++)
    {
        if(naBase[j]) continue;
        if(rc(j) < -eps) return j;
    }

    return -1; //nao tem como melhorar, chegamos no otimo
}

int Simplex::chooseLeavingRow(int entering) {
    d = bf.ftran(A.col(entering));
    x_B = bf.ftran(b);

    int row = -1;
    double minT = numeric_limits<double>::infinity();
    for (int i = 0; i < m; i++)
    {
        if(d(i) <= eps) continue;

        double t = x_B(i) / d(i);

        if(t < minT - eps){
            //novo menor t -> candidato
            minT = t;
            row = i;
        }
        else if( row != -1 && t < minT + eps && B[i] < B[row]) {
            //empate, desempata pelo menor indice
            row = i;
        }
    }
    
    return row; // -1 se ninguem tem d > 0, signfica que eh ilimitado

}

void Simplex::updateBasis(int entering, int leavingRow) {
    naBase[B[leavingRow]] = 0; //marca quem sai como nao basico
    naBase[entering] = 1; //marca quem entra como basico

    bf.update(leavingRow, entering, move(d));
    B[leavingRow] = entering;
}

// se tem artificial na base ainda depois da primeira fase, a gente tenta trocar por var original
// se nenhuma var original dar certo aqui, a gente pode descartar a linha porque a linha é redundante 
bool tirarArtificial(int pos, const MatrixXd& AAug, const MatrixXd& A, vector<int>& B, const vector<int>& rows, int nOrig, double eps){
    int k = (int)rows.size();


    MatrixXd subB(k, k);
    for (int i = 0; i < k; i++)
    {
        for (int j = 0; j < k; j++)
        {
            subB(i, j) = AAug(rows[i], B[j]);
        }
    }
    PartialPivLU<MatrixXd> subLu(subB);

    const MatrixXd& LU = subLu.matrixLU();
    VectorXd eI = VectorXd::Zero(k); //vetor canonico
    eI(pos) = 1.0;
    VectorXd z1 = LU.triangularView<Eigen::Upper>().transpose().solve(eI);
    VectorXd z2 = LU.triangularView<Eigen::UnitLower>().transpose().solve(z1);
    VectorXd z = subLu.permutationP().transpose() * z2;

    auto naBase = [&](int j) {
        for (int bj : B)
        {
            if(bj == j){
                return true;
            }
        }
        return false;
    };


    // procura uma var original nao basica na linha pos
    for (int i = 0; i < nOrig; i++)
    {
        if (naBase(i)) continue;
        double v = 0;
        for (int j = 0; j < k; j++)
        {
            v += z(j) * A(rows[j], i);
        }
        if(abs(v) > eps) {
            B[pos] = i; // artificial sai e original entra
            return true;
        }
    }
    return false; //nao achou, entao a linha é redundante
}

Result solve(VectorXd c, MatrixXd A, VectorXd b, int maxIters, int refactor, double eps) {
    int m = (int)A.rows();
    int n = (int)A.cols();

    // nessa fase 1 adiciono uma variável artifical por linha, minimizando a soma delas. se zerar tudo a gente acha a base viável só com as originais e o problema é factível
    fixSignB(A, b);

    // A aumentada pra ter as colunas artificiais
    MatrixXd AAug(m, n+m);
    AAug.leftCols(n) = A;
    AAug.rightCols(m) = MatrixXd::Identity(m, m);

    // custo 0 nas originais e 1 nas artificais
    VectorXd CAug = VectorXd::Zero(n+m);
    CAug.tail(m) = VectorXd::Ones(m);

    //base inicial so com as artificiais
    vector<int> BInit;
    BInit.reserve(m);
    for(int i = n; i < n + m; i++){
        BInit.push_back(i);
    }

    Simplex phase1(CAug, AAug, b, BInit, refactor, eps);
    Result p1 = phase1.run(maxIters);

    // se a soma das artificais é maior que 0, problema não é viavel
    if(p1.obj > eps){
        return Result{1, VectorXd(), 0.0, {}, p1.iters};
    }

    //limpa artificiais que ainda tao na base
    vector<int> B = p1.B;
    vector<int> rows(m);
    for (int i = 0; i < m; i++)
    {
        rows[i] = i;
    }

    size_t i = 0;
    while (i < B.size()) {

        //se ja eh original, nada a fazer
        if(B[i] < n) {
            i++;
            continue;
        }

        bool ok = tirarArtificial((int)i, AAug, A, B, rows, n, eps);
        if(ok){
            i++;
        }
        else {
            // se nao ok, eh porque a linha era redundante e pode descartar junto com a variavel artificial
            rows.erase(rows.begin() + i);
            B.erase(B.begin() + i);
        }
        
    }

    int k = (int)rows.size();
    MatrixXd A2(k, n);
    VectorXd b2(k);
    for (int r = 0; r < k; r++)
    {
        b2(r) = b(rows[r]);
        A2.row(r) = A.row(rows[r]);
    }

    //roda a fase 2 com a base limpa e obj verdadeiro
    Simplex phase2(c, A2, b2, B, refactor, eps);
    return phase2.run(maxIters);
}