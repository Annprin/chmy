#include <iostream>
#include  <vector>
#include <chrono>
#include <cmath>
#include <fstream>
#include <cstring>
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
// int main () {
//     // Loading matrix A from a CSV file
//     std::vector<std::vector<double>> A;
//     std::ifstream file("SLAU_var_11.csv" ) ;
//     std::string line;
//     while ( std::getline( file , line ) ) {
//         std::vector<double> row ;
//         char * token = strtok( const_cast<char *>( line.c_str() ) , " , " ) ;
//         while ( token != NULL) {
//             row . push_back ( std::stod ( token ) ) ;
//             token = strtok (NULL, " , " ) ;
//         }
//         A. push_back ( row ) ;
//     }
//     // Creating a random vector f
//     std::vector<double> f (A.size () ) ;
//     srand ( time ( nullptr ) ) ;
//     for ( int i = 0 ; i < A.size() ; i++) {
//         f [ i ] = ( double ) rand ( ) / RAND_MAX - 1 ;
//     }
//     // Performing LU decomposition
//     std::vector <std::vector<double>> L , U;
//     auto start = std::chrono::high_resolution_clock::now();
//     luDecomposition(A, L , U ) ;
//     auto end = std::chrono::high_resolution_clock::now();
//     std::chrono::duration<double> elapsed = end - start;
//     // Solving a system of equations
//     std::vector<double> x = solveWithLU (L , U, f ) ;
//     // Output of the result
//     std::cout << "Solution of the equation Ax = f: " << std::endl;
//     for ( int i = 0 ; i < x.size() ; i++) {
//         std::cout << "x [ " << i << " ] = " << x [ i ] << std::endl ;
//     }
//     //Output of the execution time
//     std::cout<< "The execution time : " << elapsed.count( )<< "seconds"<< std::endl;
//     // Calculation of the error of the solution and the maximum−norm
//     std::vector<double> Ax(A.size() , 0.0 ) ;
//     for ( int i = 0 ; i < A.size() ; i++) {
//         for (int j = 0; j < A.size(); j++) {
//             Ax[ i ] += A[ i ] [ j ] * x [ j ] ;
//         }
//     }
//     double max_error = 0.0;
//     for ( int i = 0 ; i < f.size() ; i++) {
//         double error = std::abs(Ax[ i ] - f [ i ] ) ;
//         if ( error > max_error ) {
//             max_error = error;
//         }
//     }
//     std::cout<< "Maximum is the margin of error: " << max_error << std::endl ;
//     return 0 ;
// }