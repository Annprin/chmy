#include <iostream>
#include <cmath>
#include <vector>
#include <chrono>
#include <fstream>
#include <cstring>
#include "task_1.cpp"


using namespace std;

double computeRMSError(const vector<vector<double>>& A, const vector<double>& x, const vector<double>& F);

// Вспомогательная функция для вывода вектора
void printVector(const vector<double>& v) {
    for (double val : v) {
        cout << val << " ";
    }
    cout << endl;
}

// Вычисление правой части F = Ax
vector<double> computeRightHandSide(const vector<vector<double>>& A, const vector<double>& x) {
    int n = A.size();
    vector<double> F(n, 0.0);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            F[i] += A[i][j] * x[j];
        }
    }
    return F;
}

// Метод Чебышева для решения системы Ax = F
vector<double> chebyshevMethod(const vector<vector<double>>& A, const vector<double>& F, std::vector<float> &stat, int numIterations) {
    int n = A.size();
    vector<double> x(n, 0.0);
    vector<double> xPrev(n, 0.0);
    stat.resize( numIterations ) ;
    // Оценка спектра матрицы A по теореме Гершгорина
    double rho = 0.0;
    for (int i = 0; i < n; ++i) {
        double sum = 0.0;
        for (int j = 0; j < n; ++j) {
            if (i != j) {
                sum += abs(A[i][j]);
            }
        }
        double r = sum / abs(A[i][i]);
        if (r > rho) {
            rho = r;
        }
    }

    double tau = 2.0 / (rho + sqrt(rho * rho - 1.0));  // Оптимальный параметр Чебышева

    for (int k = 0; k < numIterations; ++k) {
        double beta = (k == 0) ? 0.0 : computeRMSError(A, x, F)/computeRMSError(A, xPrev, F);
        
        for (int i = 0; i < n; ++i) {
            xPrev[i] = x[i];
            x[i] += beta * (x[i] - xPrev[i]) + tau * (F[i] - computeRightHandSide(A, x)[i]);
        }
        stat[k]=computeRMSError(A, x, F);
    }

    return x;
}

// Вычисление среднеквадратической нормы ошибки: ||Ax - F||_2
double computeRMSError(const vector<vector<double>>& A, const vector<double>& x, const vector<double>& F) {
    int n = A.size();
    vector<double> Ax(n, 0.0);

    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            Ax[i] += A[i][j] * x[j];
        }
    }

    double rmsError = 0.0;
    for (int i = 0; i < n; ++i) {
        double error = Ax[i] - F[i];
        rmsError += error * error;
    }

    return sqrt(rmsError / n);
}

int main() {

    // Loading matrix A from a CSV file
    std::vector<std::vector<double>> A;
    std::ifstream file("SLAU_var_11.csv" ) ;
    std::string line;
    while ( std::getline( file , line ) ) {
        std::vector<double> row ;
        char * token = strtok( const_cast<char *>( line.c_str() ) , " , " ) ;
        while ( token != NULL) {
            row . push_back ( std::stod ( token ) ) ;
            token = strtok (NULL, " , " ) ;
        }
        A. push_back ( row ) ;
    }
    for ( int i = 0; i < A.size() ; i++) 
        ++A[ i ][ i ];
    // Creating a random vector f
    std::vector<double> f(A.size())  ;
    srand ( time ( nullptr ) ) ;
    for ( int i = 0 ; i < A.size() ; i++) {
        f[ i ] = ( double ) rand ( ) / RAND_MAX - 1 ;
    }

    // LU -разложение
    std :: vector < std :: vector <double > > L ;
    std :: vector < std :: vector <double > > U ;
    std :: vector < std :: vector <double > > tmp_A = A ;
    luDecomposition( tmp_A , L , U ) ;

    std :: vector <double > x = solveWithLU(L , U , f ) ;

    double RMS_error_direct = computeRMSError(A, x, f);
    std::cout<< "RMS is the margin of error: " <<RMS_error_direct<< std::endl ;


    // Метод Чебышева

    int pow_of_two = 0;
    std :: vector <float> stat;
    std :: vector <double > solution ( x.size() , 0) ;
    int numIterations = 0;
    while ( computeRMSError(A, solution, f) >= RMS_error_direct )
    {
        ++pow_of_two;
        // stat;
        numIterations = pow(2 , pow_of_two );
        solution = chebyshevMethod(A , f, stat, numIterations);
    }
    // stat.shrink_to_fit() ;

    // Вывод результатов
    // cout << "Direct solution error: " << directError << endl;
    cout << "Chebyshev method solution: ";
    printVector(solution);

    return 0;
}