#include <iostream>
#include <vector>
#include <fstream>
#include <iomanip>
#include <cmath>
#include <string>

using namespace std;

typedef vector<double> Row;
typedef vector<Row> Matrix;

const double EPS = 1e-9; // Точность для сравнения с нулём

// ============================================================================
// МЕТОД ГАУССА-ЖОРДАНА: приведение к приведённому ступенчатому виду (RREF)
// ============================================================================
// ЭЛЕМЕНТАРНЫЕ ПРЕОБРАЗОВАНИЯ МАТРИЦ (как требуется в задании):
// 1. Перестановка двух строк местами — для выбора главного элемента
// 2. Умножение строки на ненулевое число — нормировка ведущего элемента до 1
// 3. Прибавление к одной строке другой, умноженной на число — обнуление столбца
// ============================================================================
void toRREF(Matrix& matrix, int M, int N, vector<int>& pivotPos, int& rank) {
    pivotPos.assign(N, -1);
    rank = 0;
    int pivotRow = 0;

    for (int col = 0; col < N && pivotRow < M; ++col) {
        // Поиск строки с максимальным элементом в текущем столбце (частичный выбор)
        int sel = pivotRow;
        for (int i = pivotRow; i < M; ++i) {
            if (abs(matrix[i][col]) > abs(matrix[sel][col]))
                sel = i;
        }

        if (abs(matrix[sel][col]) < EPS) continue; // Столбец из нулей → свободная переменная

        // === Элементарное преобразование 1: Перестановка строк ===
        swap(matrix[sel], matrix[pivotRow]);

        // === Элементарное преобразование 2: Умножение строки на число ===
        double pivotVal = matrix[pivotRow][col];
        for (int j = col; j <= N; ++j) { // N — индекс столбца свободных членов
            matrix[pivotRow][j] /= pivotVal;
        }

        // === Элементарное преобразование 3: Прибавление кратной строки ===
        for (int i = 0; i < M; ++i) {
            if (i != pivotRow) {
                double factor = matrix[i][col];
                for (int j = col; j <= N; ++j) {
                    matrix[i][j] -= factor * matrix[pivotRow][j];
                }
            }
        }

        pivotPos[col] = pivotRow;
        pivotRow++;
        rank++;
    }
}

// Печать матрицы в файл (с разделителем для свободных членов)
void printMatrix(const Matrix& m, int M, int N, ofstream& out) {
    for (int i = 0; i < M; ++i) {
        for (int j = 0; j <= N; ++j) {
            if (j == N) out << "| ";
            out << setw(10) << fixed << setprecision(4) << m[i][j] << " ";
        }
        out << endl;
    }
    out << endl;
}

// Анализ и вывод решения системы
void solveSystem(Matrix& matrix, int M, int N, ofstream& out,
    vector<int>& pivotPos, int& rank, bool& isConsistent) {

    toRREF(matrix, M, N, pivotPos, rank);

    out << "=== Матрица после метода Гаусса-Жордана (RREF) ===" << endl;
    printMatrix(matrix, M, N, out);
    out << "Ранг матрицы: " << rank << "\n";

    // Проверка на совместность: если есть строка [0 0 ... 0 | b], b≠0 → нет решений
    isConsistent = true;
    for (int i = 0; i < M; ++i) {
        bool allZero = true;
        for (int j = 0; j < N; ++j) {
            if (abs(matrix[i][j]) > EPS) {
                allZero = false;
                break;
            }
        }
        if (allZero && abs(matrix[i][N]) > EPS) {
            isConsistent = false;
            break;
        }
    }

    if (!isConsistent) {
        out << "\nСистема несовместна (решений нет)." << endl;
        return;
    }

    if (rank == N) {
        // === ЗАДАНИЕ 2: Единственное решение ===
        out << "\n=== ЗАДАНИЕ 2: Единственное решение ===" << endl;
        for (int j = 0; j < N; ++j) {
            if (pivotPos[j] != -1) {
                out << "X" << j + 1 << " = " << fixed << setprecision(4)
                    << matrix[pivotPos[j]][N] << endl;
            }
        }
    }
    else {
        // === ЗАДАНИЕ 3: Общее решение ===
        out << "\n=== ЗАДАНИЕ 3: Общее решение (бесконечно много решений) ===" << endl;

        // Частное решение (все свободные переменные = 0)
        out << "\nЧастное решение:" << endl;
        for (int j = 0; j < N; ++j) {
            if (pivotPos[j] != -1) {
                out << "X" << j + 1 << " = " << fixed << setprecision(4)
                    << matrix[pivotPos[j]][N] << endl;
            }
            else {
                out << "X" << j + 1 << " = 0 (свободная)" << endl;
            }
        }

        // Базисные векторы однородной системы
        out << "\nБазисные векторы однородной системы (умножаются на C1, C2...):" << endl;
        int basisNum = 1;
        for (int freeCol = 0; freeCol < N; ++freeCol) {
            if (pivotPos[freeCol] == -1) { // свободная переменная
                out << "\nВектор для X" << freeCol + 1 << " (C" << basisNum++ << "):" << endl;
                for (int j = 0; j < N; ++j) {
                    double val = 0.0;
                    if (j == freeCol) {
                        val = 1.0; // сама свободная переменная
                    }
                    else if (pivotPos[j] != -1) {
                        val = -matrix[pivotPos[j]][freeCol]; // базисная через свободную
                    }
                    out << "  Компонента X" << j + 1 << " = " << fixed << setprecision(4) << val << endl;
                }
            }
        }
        out << "\nОбщее решение: X = X_частное + C1*V1 + C2*V2 + ..." << endl;
    }
}

// ============================================================================
// MAIN
// ============================================================================
int main() {
    setlocale(LC_ALL, "Russian");

    string inputFilename;
    cout << "Введите имя входного файла (по умолчанию: input.txt): ";
    cin >> inputFilename;
    if (inputFilename.empty()) inputFilename = "input.txt";

    ifstream in(inputFilename);
    if (!in.is_open()) {
        cerr << "Ошибка: не удалось открыть файл " << inputFilename << endl;
        return 1;
    }

    int M, N;
    in >> M >> N;
    Matrix matrix(M, Row(N + 1)); // расширенная матрица [A|b]

    for (int i = 0; i < M; ++i)
        for (int j = 0; j <= N; ++j)
            in >> matrix[i][j];
    in.close();

    ofstream out("output.txt");
    if (!out.is_open()) {
        cerr << "Ошибка: не удалось создать output.txt" << endl;
        return 1;
    }

    out << "Исходная система: " << M << " уравнений, " << N << " неизвестных" << endl;
    printMatrix(matrix, M, N, out);

    // Решение системы
    vector<int> pivotPos;
    int rank;
    bool isConsistent;
    solveSystem(matrix, M, N, out, pivotPos, rank, isConsistent);

    out.close();
    cout << "Результат сохранён в output.txt" << endl;

    // ========================================================================
    // БОНУС А: Пересечение двух прямых (только если система 2×2 и решение единственное)
    // ========================================================================
    if (M == 2 && N == 2 && isConsistent && rank == 2) {
        double x = matrix[pivotPos[0]][2]; // свободный член для X1
        double y = matrix[pivotPos[1]][2]; // свободный член для X2

        cout << "\n[Бонус А] Точка пересечения прямых: ("
            << fixed << setprecision(4) << x << ", " << y << ")" << endl;

        // Сохраняем координаты для Python-скрипта
        ofstream pfile("points.txt");
        if (pfile.is_open()) {
            pfile << fixed << setprecision(4) << x << " " << y << endl;
            pfile.close();

            cout << "Запуск визуализации..." << endl;
#ifdef _WIN32
            system("python draw_script.py");
#else
            system("python3 draw_script.py");
#endif
        }
        else {
            cerr << "Warning: не удалось создать points.txt для визуализации" << endl;
        }
    }
    else if (M == 2 && N == 2) {
        cout << "\n[Бонус А] Прямые не пересекаются в одной точке (параллельны или совпадают)." << endl;
    }

    return 0;
}