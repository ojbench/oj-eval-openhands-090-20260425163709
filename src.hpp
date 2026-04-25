#ifndef SRC_HPP
#define SRC_HPP

#include <iostream>
#include <string>
#include <algorithm>
#include <cmath>
#include <exception>
#include "fraction.hpp"

class matrix {
private:

    // m行n列的矩阵，用动态二维数组存储，每个元素是分数类实例
    int m, n;
    fraction **data;

public:

    // 默认构造函数
    matrix() {
        m = n = 0;
        data = nullptr;
    }

    // 构造函数，构建 m_*n_ 的矩阵，矩阵元素设为0。
    matrix(int m_, int n_) : m(m_), n(n_) {
        if (m > 0 && n > 0) {
            data = new fraction*[m];
            for (int i = 0; i < m; ++i) {
                data[i] = new fraction[n];
            }
        } else {
            data = nullptr;
        }
    }

    // 拷贝构造函数，构建与 obj 完全相同的矩阵。
    matrix(const matrix &obj) : m(obj.m), n(obj.n) {
        if (m > 0 && n > 0) {
            data = new fraction*[m];
            for (int i = 0; i < m; ++i) {
                data[i] = new fraction[n];
                for (int j = 0; j < n; ++j) {
                    data[i][j] = obj.data[i][j];
                }
            }
        } else {
            data = nullptr;
        }
    }

    // 移动拷贝构造函数。
    matrix(matrix &&obj) noexcept : m(obj.m), n(obj.n), data(obj.data) {
        obj.m = obj.n = 0;
        obj.data = nullptr;
    }

    // 析构函数。
    ~matrix() {
        if (data) {
            for (int i = 0; i < m; ++i) {
                delete[] data[i];
            }
            delete[] data;
        }
    }

    // 重载赋值号。
    matrix &operator=(const matrix &obj) {
        if (this == &obj) return *this;
        if (data) {
            for (int i = 0; i < m; ++i) {
                delete[] data[i];
            }
            delete[] data;
        }
        m = obj.m;
        n = obj.n;
        if (m > 0 && n > 0) {
            data = new fraction*[m];
            for (int i = 0; i < m; ++i) {
                data[i] = new fraction[n];
                for (int j = 0; j < n; ++j) {
                    data[i][j] = obj.data[i][j];
                }
            }
        } else {
            data = nullptr;
        }
        return *this;
    }

    // 重载括号，返回矩阵的第i行(1-based)、第j列(0-based)的元素的引用。如果 i、j 不合法，抛出 matrix_error 错误。
    fraction &operator()(int i, int j) {
        if (i < 1 || i > m || j < 0 || j >= n) throw matrix_error();
        return data[i - 1][j];
    }

    // 重载乘号，返回矩阵乘法 lhs * rhs 的结果。如果 lhs 的列数与 rhs 的行数不相等，抛出 matrix_error 错误。
    friend matrix operator*(const matrix &lhs, const matrix &rhs) {
        if (lhs.n != rhs.m) throw matrix_error();
        matrix res(lhs.m, rhs.n);
        for (int i = 1; i <= lhs.m; ++i) {
            for (int j = 0; j < rhs.n; ++j) {
                for (int k = 0; k < lhs.n; ++k) {
                    res(i, j) = res(i, j) + lhs.data[i - 1][k] * rhs.data[k][j];
                }
            }
        }
        return res;
    }

    // 返回矩阵的转置。若矩阵为空，抛出 matrix_error 错误。
    matrix transposition() {
        if (m == 0 || n == 0) throw matrix_error();
        matrix res(n, m);
        for (int i = 1; i <= m; ++i) {
            for (int j = 0; j < n; ++j) {
                res(j + 1, i - 1) = data[i - 1][j];
            }
        }
        return res;
    }

    // 返回矩阵的行列式。建议用高斯消元实现。若矩阵不是方阵或为空，抛出 matrix_error 错误。
    fraction determination() {
        if (m != n || m == 0) throw matrix_error();
        matrix temp(*this);
        fraction det(1);
        for (int i = 1; i <= m; ++i) {
            int pivot = i;
            while (pivot <= m && temp(pivot, i - 1) == fraction(0)) pivot++;
            if (pivot > m) return fraction(0);
            if (pivot != i) {
                std::swap(temp.data[i - 1], temp.data[pivot - 1]);
                det = det * fraction(-1);
            }
            det = det * temp(i, i - 1);
            fraction div = temp(i, i - 1);
            for (int j = i + 1; j <= m; ++j) {
                fraction factor = temp(j, i - 1) / div;
                for (int k = i - 1; k < m; ++k) {
                    temp(j, k) = temp(j, k) - factor * temp(i, k);
                }
            }
        }
        return det;
    }
};

class resistive_network {
private:

    // 节点数量 和 接线数量
    int interface_size, connection_size;

    // 矩阵A 和 矩阵C
    matrix adjacency, conduction;

public:

    // 设置电阻网络，构建矩阵A和C。节点数量为interface_size_，接线数量为connection_size_。
    //       对于 1<=i<=connection_size_，从节点from[i-1]到节点to[i-1]有接线，对应电阻为resistance[i-1]。
    //       保证接线使得电阻网络联通，from[i-1] < to[i-1]，resitance[i-1] > 0，均合法。
    resistive_network(int interface_size_, int connection_size_, int from[], int to[], fraction resistance[])
        : interface_size(interface_size_), connection_size(connection_size_),
          adjacency(connection_size_, interface_size_), conduction(connection_size_, connection_size_) {
        for (int k = 0; k < connection_size; ++k) {
            adjacency(k + 1, from[k] - 1) = fraction(1);
            adjacency(k + 1, to[k] - 1) = fraction(-1);
            conduction(k + 1, k) = fraction(1) / resistance[k];
        }
    }

    ~resistive_network() = default;

    // 返回节点 interface_id1 和 interface_id2 (1-based)之间的等效电阻。
    //       保证 interface_id1 <= interface_id2 均合法。
    fraction get_equivalent_resistance(int interface_id1, int interface_id2) {
        if (interface_id1 == interface_id2) return fraction(0);
        int n = interface_size;
        matrix AT = adjacency.transposition();
        matrix L = AT * conduction * adjacency;
        matrix L_reduced(n - 1, n - 1);
        for (int i = 1; i < n; ++i) {
            for (int j = 0; j < n - 1; ++j) {
                L_reduced(i, j) = L(i, j);
            }
        }
        fraction detL_reduced = L_reduced.determination();
        
        matrix L_ij(n, n);
        for(int i=1; i<=n; ++i) {
            for(int j=0; j<n; ++j) {
                L_ij(i, j) = L(i, j);
            }
        }
        // Add 1 to row interface_id1 and interface_id2
        // Actually we need to add 1 to (id1, id1), (id2, id2), and -1 to (id1, id2), (id2, id1)
        // But the formula is R = det(L + J) / det(L_reduced) where J has 1 at (id1,id1), (id2,id2), -1 at (id1,id2), (id2,id1)
        // and we remove the last row/column.
        matrix L_prime(n - 1, n - 1);
        for (int i = 1; i < n; ++i) {
            for (int j = 0; j < n - 1; ++j) {
                fraction val = L(i, j);
                if (i == interface_id1 && j == interface_id1 - 1) val = val + fraction(1);
                else if (i == interface_id2 && j == interface_id2 - 1) val = val + fraction(1);
                else if (i == interface_id1 && j == interface_id2 - 1) val = val - fraction(1);
                else if (i == interface_id2 && j == interface_id1 - 1) val = val - fraction(1);
                L_prime(i, j) = val;
            }
        }
        return L_prime.determination() / detL_reduced - fraction(1);
    }

    // 在给定节点电流I的前提下，返回节点id(1-based)的电压。认为节点interface_size(1-based)的电压为0。
    //       对于 1<=i<=interface_size，节点i(1-based)对应电流为 current[i-1]。
    //       保证 current 使得电阻网络有解，id < interface_size 合法。
    fraction get_voltage(int id, fraction current[]) {
        int n = interface_size;
        matrix AT = adjacency.transposition();
        matrix L = AT * conduction * adjacency;
        matrix L_reduced(n - 1, n - 1);
        for (int i = 1; i < n; ++i) {
            for (int j = 0; j < n - 1; ++j) {
                L_reduced(i, j) = L(i, j);
            }
        }
        matrix I_reduced(n - 1, 1);
        for (int i = 1; i < n; ++i) {
            I_reduced(i, 0) = current[i - 1];
        }
        
        fraction detL = L_reduced.determination();
        matrix temp(n - 1, n - 1);
        for (int j = 0; j < n - 1; ++j) {
            for (int i = 1; i < n; ++i) {
                if (j == id - 1) {
                    temp(i, j) = I_reduced(i, 0);
                } else {
                    temp(i, j) = L_reduced(i, j);
                }
            }
        }
        return temp.determination() / detL;
    }

    // 在给定节点电压U的前提下，返回电阻网络的功率。
    //       对于 1<=i<=interface_size，节点i(1-based)对应电压为 voltage[i-1]。
    //       保证 voltage 合法。
    fraction get_power(fraction voltage[]) {
        int n = interface_size;
        matrix U(n, 1);
        for (int i = 0; i < n; ++i) U(i + 1, 0) = voltage[i];
        matrix AT = adjacency.transposition();
        matrix L = AT * conduction * adjacency;
        matrix LU = L * U;
        fraction power(0);
        for (int i = 0; i < n; ++i) {
            power = power + U(i + 1, 0) * LU(i + 1, 0);
        }
        return power;
    }
};

#endif //SRC_HPP