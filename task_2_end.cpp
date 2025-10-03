#include <iostream>
#include <cmath>
#include <vector>
#include <chrono>
#include <fstream>
#include <cstring>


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

std :: vector <int > setTheta(int m )
{
    if ( m == 1) 
        return std :: vector <int >{0 , 1};
    m = m / 2;
    std :: vector <int > prev_set = setTheta( m ) ;
    std :: vector <int > result ( m * 2 + 1) ;
    for ( int i = 1; i <= m ; ++ i ){
        result [2 * i ] = 4 * m - prev_set [ i ];
        result [2 * i - 1] = prev_set [ i ];
    }
    return result;
}


// Метод Чебышева для решения системы Ax = F
vector<double> chebyshevMethod(const vector<vector<double>>& A, const vector<double>& F, int numIterations) {
    int n = A.size();
    cout<<"n = "<<n<<endl;
    vector<double> x(n, 0.0);
    vector<double> xPrev(n, 0.0);
    // Оценка спектра матрицы A по теореме Гершгорина
    double lambdaMax = 0.0;
    double lambdaMin = 0.0;
    for (int i = 0; i < n; ++i) {
        double sum = 0.0;
        for (int j = 0; j < n; ++j) {
            if (i != j) {
                sum += abs(A[i][j]);
            }
        }
        if ( i == 0) {
            lambdaMin = sum;
        } else if ( lambdaMin > sum ) 
            lambdaMin = A [ i ][ i ] - sum ;
        if ( A [ i ][ i ] + sum > lambdaMax )
            lambdaMax = A [ i ][ i ] + sum ;
    }
    double tau0 = 2.0 / ( lambdaMax + lambdaMin ) ;
    double ro = ( lambdaMax - lambdaMin ) / ( lambdaMax + lambdaMin ) ;
    std::vector <double> tauParameters(n+1);
    for (int k = 0; k < numIterations; ++k) {
        double tau = tau0 / (1 - tauParameters [ k + 1] * ro ) ;
        for (int i = 0; i < n ; ++ i ) {
            double sum = 0.0;
            for (int j = 0; j < n ; ++ j ) {
                sum += A [ i ][ j ] * xPrev [ j ];
            }
            xPrev[i] = x[i];
            x [ i ] = xPrev [ i ] + tau * ( F [ i ] - sum ) ;
        }
        //stat [ k ] = std_norm ( F - A * x ) ;
        //xPrev = x ;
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

// Function for performing LU−decom position
void luDecomposition ( std::vector<std::vector<double>>& A, std::vector<std::vector<double>>& L , std::vector <std::vector<double>>& U) {
    int n = A.size( ) ;
    L = std::vector<std::vector<double >>(n , std::vector<double >(n , 0.0 ) ) ;
    U = std::vector<std::vector<double >>(n , std::vector<double >(n , 0.0 ) ) ;
    for ( int i = 0 ; i < n ; i++) {
        L [ i ] [ i ] = 1.0 ;
        for ( int j = i ; j < n ; j++) {
            double sum = 0.0 ;
            for ( int k = 0 ; k < i ; k++) {
                sum += L [ i ] [ k ] * U[ k ] [ j ] ;
            }
            U[ i ] [ j ] = A[ i ] [ j ] - sum ;
        }
        for ( int j = i + 1 ; j < n ; j++) {
            double sum = 0.0 ;
            for ( int k = 0 ; k < i ; k++) {
                sum += L [ j ] [ k ] * U[ k ] [ i ] ;
            }
            L [ j ] [ i ] = (A[ j ] [ i ] - sum ) / U[ i ] [ i ] ;
        }
    }
}
// A function for solving a system of equations using LU−decomposition
std::vector<double> solveWithLU ( const std::vector<std::vector<double>>& L , const std::vector<std::vector<double>>& U, const std::vector<double>& f ) {
    int n = L.size();
    std::vector<double> y ( n , 0.0 ) ;
    std::vector<double> x ( n , 0.0 ) ;
    // Solution Ly = f
    for ( int i = 0 ; i < n ; i++) {
        y [ i ] = f [ i ] ;
        for ( int j = 0 ; j < i ; j++) {
            y [ i ] -= L [ i ] [ j ] * y [ j ] ;
        }
    }
    // Solution Ux = y
    for ( int i = n - 1 ; i >= 0 ; i --) {
        x [ i ] = y [ i ] ;
        for ( int j = i + 1 ; j < n ; j++) {
            x [ i ] -= U[ i ] [ j ] * x [ j ] ;
        }
        x [ i ] /= U[ i ] [ i ] ;
    }
    return x;
}

int main() {

    // Loading matrix A from a CSV file
    std::vector<std::vector<double>> A;
    std::ifstream file("SLAU_var_11.csv" ) ;
    std::string line;
    while ( std::getline( file , line ) ) {
        std::vector<double> row;
        char* token = strtok( const_cast<char *>( line.c_str() ) , " , " ) ;
        while ( token != NULL) {
            row.push_back ( std::stod ( token ) ) ;
            token = strtok (NULL, " , " ) ;
        }
        A.push_back ( row ) ;
    }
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
        solution = chebyshevMethod(A , f, numIterations);
    }

    // Вывод результатов
    std::cout<< "RMS is the margin of error: " <<computeRMSError(A, solution, f)<< std::endl ;
    // cout << "Direct solution error: " << directError << endl;
    cout << "Chebyshev method solution: ";
    //printVector(solution);

    return 0;
}