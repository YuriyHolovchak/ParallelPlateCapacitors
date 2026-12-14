#include <vector>
#include <iostream>
#include <fstream>
#include <cmath>

// LAPACK solver declaration
extern "C" {
    void dgesv_(int* n, int* nrhs, double* a, int* lda, int* ipiv, double* b, int* ldb, int* info);
}

// A finite differences method will be used, as seen in Yew, Alice. “Numerical differentiation: finite differences,” Brown University, 2011,
// https://www.dam.brown.edu/people/alcyew/handouts/numdiff.pdf?

// This C++ code was entirely restructured from a MATLAB code named gausmat provided by Dr. Oelgoetz from Austin Peay State University.

int main() {
    // Initialize parameters (matching MATLAB code)
    int N = 10 * 3 * 3;
    int pts = N * N;
    int pplate = N / 3;
    int mplate = 2 * N / 3;
    int platel = N / 3;
    int plater = 2 * N / 3;
    double voltage = 10.0;
    
    // Create matrix and RHS vector
    std::vector<double> Matrix(pts * pts, 0.0);
    std::vector<double> rhs(pts, 0.0);
    std::vector<int> IPIV(pts); // For LAPACK
    
    // Set boundary conditions - top and bottom
    for(int i = 1; i <= N; i++) {
        int j = 1;
        int p = N * (i-1) + (j-1);
        Matrix[p + p*pts] = 1.0;
        
        j = N;
        p = N * (i-1) + (j-1);
        Matrix[p + p*pts] = 1.0;
    }
    
    // Set boundary conditions - left and right
    for(int j = 2; j <= N-1; j++) {
        int i = 1;
        int p = N * (i-1) + (j-1);
        Matrix[p + p*pts] = 1.0;
        
        i = N;
        p = N * (i-1) + (j-1);
        Matrix[p + p*pts] = 1.0;
    }
    
    // Fill interior points
    for(int i = 2; i <= N-1; i++) {
        if(i != pplate && i != mplate) {
            for(int j = 2; j <= N-1; j++) {
                int p = N * (i-1) + (j-1);
                Matrix[p + (p+N)*pts] = 1.0;    // Above
                Matrix[p + (p-N)*pts] = 1.0;    // Below
                Matrix[p + (p+1)*pts] = 1.0;    // Right
                Matrix[p + (p-1)*pts] = 1.0;    // Left
                Matrix[p + p*pts] = -4.0;       // Center
            }
        }
    }
    
    // Handle positive plate
    int i = pplate;
    for(int j = 1; j <= platel-1; j++) {
        int p = N * (i-1) + (j-1);
        Matrix[p + (p+N)*pts] = 1.0;
        Matrix[p + (p-N)*pts] = 1.0;
        Matrix[p + (p+1)*pts] = 1.0;
        Matrix[p + (p-1)*pts] = 1.0;
        Matrix[p + p*pts] = -4.0;
    }
    
    for(int j = platel; j <= plater; j++) {
        int p = N * (i-1) + (j-1);
        Matrix[p + p*pts] = 1.0;
        rhs[p] = voltage;
    }
    
    for(int j = plater+1; j <= N; j++) {
        int p = N * (i-1) + (j-1);
        Matrix[p + (p+N)*pts] = 1.0;
        Matrix[p + (p-N)*pts] = 1.0;
        Matrix[p + (p+1)*pts] = 1.0;
        Matrix[p + (p-1)*pts] = 1.0;
        Matrix[p + p*pts] = -4.0;
    }
    
    // Handle negative plate
    i = mplate;
    for(int j = 1; j <= platel-1; j++) {
        int p = N * (i-1) + (j-1);
        Matrix[p + (p+N)*pts] = 1.0;
        Matrix[p + (p-N)*pts] = 1.0;
        Matrix[p + (p+1)*pts] = 1.0;
        Matrix[p + (p-1)*pts] = 1.0;
        Matrix[p + p*pts] = -4.0;
    }
    
    for(int j = platel; j <= plater; j++) {
        int p = N * (i-1) + (j-1);
        Matrix[p + p*pts] = 1.0;
        rhs[p] = -voltage;
    }
    
    for(int j = plater+1; j <= N; j++) {
        int p = N * (i-1) + (j-1);
        Matrix[p + (p+N)*pts] = 1.0;
        Matrix[p + (p-N)*pts] = 1.0;
        Matrix[p + (p+1)*pts] = 1.0;
        Matrix[p + (p-1)*pts] = 1.0;
        Matrix[p + p*pts] = -4.0;
    }
    
    // Solve using LAPACK: for more information on LAPACK, visit https://www.netlib.org/lapack/

    int nrhs = 1;
    int info;
    dgesv_(&pts, &nrhs, Matrix.data(), &pts, IPIV.data(), rhs.data(), &pts, &info);
    
    if(info != 0) {
        std::cerr << "LAPACK solver failed!" << std::endl;
        return 1;
    }
    
    // Write solution to file in format MATLAB can read
    std::ofstream outFile("solution.txt");
    for(int i = 0; i < N; i++) {
        for(int j = 0; j < N; j++) {
            outFile << rhs[i*N + j];
            if(j < N-1) outFile << " ";
        }
        outFile << std::endl;
    }
    outFile.close();
    
    return 0;
}
