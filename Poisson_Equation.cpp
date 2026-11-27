#include <iostream>
#include <cmath>
#include <iomanip>
#include <fstream>
using namespace std;
 
#define pi 3.1415926535897932
#define l1 2 
#define l2 3
 
// Свободный член уравнения
double f(double x, double y) {
	return 8 * pow(cos(x + y), 2) - 4;
}
 
double uLeft(double y) {
	return pow(sin(y), 2);
}
 
double uRight(double y) {
	return pow(sin(y + 2), 2);
}
 
double uDown(double x) {
	return pow(sin(x), 2);
}
 
double uUp(double x) {
	return pow(sin(x + 3), 2);
}
 
double uExact(double x, double y) {
	return pow(sin(x + y), 2);
}
 
double** createArray(int n, int m) {
	double** u = new double* [n + 1];
	for (int count = 0; count < n + 1; count++)
		u[count] = new double[m + 1];
	return u;
}
 
void deleteArray(double** u, int n) {
	for (int count = 0; count <= n; count++) {
		delete[] u[count];
	}
	delete[] u;
}
 
double conditionStop(double** u, double** uLast, int n_x, int n_y) {
	double norm = 0;
	for (int i = 1; i < n_x - 1; i++) {
		for (int j = 1; j < n_y - 1; j++) {
			if (fabs(u[i][j] - uLast[i][j]) > norm)
				norm = fabs(u[i][j] - uLast[i][j]);
		}
	}
	return norm;
}
 
int main() {
	cout << setprecision(10) << fixed;
	const double eps = 0.0001;
	double h1 = 0.1;
	double h2 = 0.1;
	int n_x = l1 / h1 + 1;
	int n_y = l2 / h2 + 1;
 
	double delta = ((2 * h1 * h1) / (h1 * h1 + h2 * h2)) * sin((pi * h1) / (2 * l1)) + ((2 * h1 * h1) / (h1 * h1 + h2 * h2)) * sin((pi * h2) / (2 * l2));
	double omega = 2 / (1 + sqrt(delta * (2 - delta)));
 
	double norm = eps + 1;
	double** u = createArray(n_x, n_y);
	double uLast;
 
	for (int i = 0; i < n_x; i++) {
		u[i][0] = uDown(i * h1);
		u[i][n_y - 1] = uUp(i * h1);
	}
 
	for (int j = 0; j < n_y; j++) {
		u[0][j] = uLeft(j * h2);
		u[n_x - 1][j] = uRight(j * h2);
	}
 
	for (int i = 1; i < n_x - 1; i++)
		for (int j = 1; j < n_y - 1; j++)
			u[i][j] = 0;
 
	while (norm > eps) {
		norm = 0;
		for (int j = 1; j < n_y - 1; j++) {
			for (int i = 1; i < n_x - 1; i++) {
				uLast = u[i][j];
				//u[i][j] = (((u[i - 1][j] + u[i + 1][j]) / pow(h1, 2)) + ((u[i][j - 1] + u[i][j + 1]) / pow(h2, 2)) - f(i * h1, j * h2)) / ((2 / pow(h1, 2)) + (2 / pow(h2, 2)));
				u[i][j] = ((1 - omega) * u[i][j]) + omega * (((u[i - 1][j] + u[i + 1][j]) / pow(h1, 2)) + ((u[i][j - 1] + u[i][j + 1]) / pow(h2, 2)) - f(i * h1, j * h2)) / ((2 / pow(h1, 2)) + (2 / pow(h2, 2)));
				norm = max(norm, fabs(u[i][j] - uLast));
			}
		}
 
		cout << norm << endl;
	}
 
	double inaccuracy = 0;
	for (int i = 1; i < n_x - 1; i++) {
		for (int j = 1; j < n_y - 1; j++) {
			if (fabs(u[i][j] - uExact(i * h1, j * h2)) > inaccuracy)
				inaccuracy = fabs(u[i][j] - uExact(i * h1, j * h2));
		}
	}
	cout << "The maximum error with an exact solution:\n" << inaccuracy << endl;
 
	/*for (int i = 0; i < n_x; i++) {
		for (int j = 0; j < n_y; j++) {
			cout << u[i][j] << '\t';
		}
		cout << '\n';
	}*/
 
	/*ofstream out("results.csv");
	for (int i = 0; i < n_x; i++) {
		for (int j = 0; j < n_y; j++) {
			out << u[i][j] << ";";
		}
		out << '\n';
	}
	out.close();
	cout << "The data is saved to a file 'results.csv'.\n";*/
 
	//plotSolution(u, n_x, n_y, h1, h2);
 
	deleteArray(u, n_x);
 
	return 0;
}