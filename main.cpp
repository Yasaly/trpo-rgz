#include "UPoly.h"

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
    void Check(bool ok, const string& name) {
        if (!ok) {
            throw runtime_error("Test failed: " + name);
        }
        cout << "[OK] " << name << '\n';
    }

    bool EqualDouble(double a, double b, double eps = 1e-9) {
        return fabs(a - b) < eps;
    }

    void DemoOperations(void) {
        cout << "\n=== Demonstration of all operations ===\n";
        cout << boolalpha;

        cout << "\n--- TMember ---\n";
        TMember M(6, 3);
        TMember M0;
        cout << "Constructor: TMember(6, 3) = " << M << '\n';
        cout << "Constructor: TMember() = " << M0 << '\n';
        cout << "Degree: M.Degree() = " << M.Degree() << '\n';
        cout << "Coeff: M.Coeff() = " << M.Coeff() << '\n';

        TMember T(2, 1);
        T.Degree(4);
        T.Coeff(5);
        cout << "Write Degree and Coeff: TMember(2, 1) -> " << T << '\n';
        cout << "Equal: " << M << " == " << TMember(6, 3) << " -> " << (M == TMember(6, 3)) << '\n';
        cout << "Diff: (" << M << ")' = " << M.Diff() << '\n';
        cout << "Eval: " << M << ", x = 2 -> " << M.Eval(2.0) << '\n';
        cout << "Member: " << M.Member() << '\n';

        cout << "\n--- TPoly ---\n";
        TPoly P0;
        TPoly P1(6, 3);
        TPoly P = TPoly::FromTerms({TMember(1, 3), TMember(2, 1), TMember(1, 0)});
        TPoly Q = TPoly::FromTerms({TMember(3, 2), TMember(-2, 1), TMember(5, 0)});

        cout << "Constructor: TPoly() = " << P0 << '\n';
        cout << "Constructor: TPoly(6, 3) = " << P1 << '\n';
        cout << "P = " << P << '\n';
        cout << "Q = " << Q << '\n';
        cout << "Degree: P.Degree() = " << P.Degree() << '\n';
        cout << "Coeff: P.Coeff(1) = " << P.Coeff(1) << '\n';
        cout << "Coeff: P.Coeff(4) = " << P.Coeff(4) << '\n';
        cout << "Add: P + Q = " << (P + Q) << '\n';
        cout << "Subtract: P - Q = " << (P - Q) << '\n';
        cout << "Minus: -P = " << (-P) << '\n';
        cout << "Multiply: (1 + X) * (1 - X) = "
                  << (TPoly::FromTerms({TMember(1, 0), TMember(1, 1)}) *
                      TPoly::FromTerms({TMember(1, 0), TMember(-1, 1)})) << '\n';
        cout << "Equal: P == Q -> " << (P == Q) << '\n';
        cout << "Equal: P == P -> " << (P == P) << '\n';
        cout << "Diff: P' = " << P.Diff() << '\n';
        cout << "Eval: P(2) = " << P.Eval(2.0) << '\n';
        cout << "Element: P.Element(0) = " << P.Element(0) << '\n';
        cout << "Element: P[2] = " << P[2] << '\n';

        TPoly C = P;
        C.Clear();
        cout << "Clear: C = " << C << '\n';
    }

    void TestTMember(void) {
        cout << "\n=== Tests for TMember ===\n";

        TMember M0;
        Check(M0.Coeff() == 0 && M0.Degree() == 0, "TMember default constructor");
        Check(M0.Member() == "0*X^0", "TMember Member for zero");

        TMember M(6, 3);
        Check(M.Coeff() == 6 && M.Degree() == 3, "TMember constructor 6*X^3");
        Check(M.Member() == "6*X^3", "TMember Member for 6*X^3");
        Check(M == TMember(6, 3), "TMember equality");
        Check(M != TMember(6, 2), "TMember inequality");

        TMember D = M.Diff();
        Check(D == TMember(18, 2), "TMember Diff: 6*X^3 -> 18*X^2");
        Check(EqualDouble(M.Eval(2.0), 48.0), "TMember Eval: 6*2^3 = 48");
        Check((-M) == TMember(-6, 3), "TMember unary minus");

        M.Coeff(0);
        Check(M == TMember(0, 0), "TMember Coeff(0) normalizes d to 0");

        M.Coeff(4);
        M.Degree(5);
        Check(M == TMember(4, 5), "TMember writers");
    }

    void TestTPoly(void) {
        cout << "\n=== Tests for TPoly ===\n";

        TPoly P0;
        Check(P0.IsZero(), "TPoly default constructor creates zero polynomial");
        Check(P0.Poly() == "0*X^0", "TPoly Poly for zero");
        Check(P0.Degree() == 0, "TPoly Degree for zero is 0");

        TPoly P1(6, 3);
        Check(P1.Poly() == "6*X^3", "TPoly monomial constructor 6*X^3");
        Check(P1.Degree() == 3, "TPoly Degree for 6*X^3");
        Check(P1.Coeff(3) == 6, "TPoly Coeff existing d");
        Check(P1.Coeff(4) == 0, "TPoly Coeff missing d");

        TPoly P = TPoly::FromTerms({TMember(1, 3), TMember(2, 1), TMember(1, 0)});
        TPoly Q = TPoly::FromTerms({TMember(3, 2), TMember(-2, 1), TMember(5, 0)});

        Check(P.Poly() == "1*X^0 + 2*X^1 + 1*X^3", "TPoly FromTerms normalizes order");
        Check(P.Count() == 3, "TPoly Count");
        Check(P.Element(0) == TMember(1, 0), "TPoly Element(0)");
        Check(P[2] == TMember(1, 3), "TPoly operator[]");

        TPoly S = P + Q;
        Check(S == TPoly::FromTerms({TMember(6, 0), TMember(3, 2), TMember(1, 3)}), "TPoly addition with like terms: P + Q");
        Check(S.Poly() == "6*X^0 + 3*X^2 + 1*X^3", "TPoly addition string");

        TPoly R = P - Q;
        Check(R == TPoly::FromTerms({TMember(-4, 0), TMember(4, 1), TMember(-3, 2), TMember(1, 3)}), "TPoly subtraction: P - Q");

        TPoly N = -P;
        Check(N == TPoly::FromTerms({TMember(-1, 0), TMember(-2, 1), TMember(-1, 3)}), "TPoly unary minus");

        TPoly B = TPoly::FromTerms({TMember(1, 0), TMember(1, 1)}) *
                  TPoly::FromTerms({TMember(1, 0), TMember(-1, 1)});
        Check(B == TPoly::FromTerms({TMember(1, 0), TMember(-1, 2)}), "TPoly multiplication: (1 + X)(1 - X) = 1 - X^2");
        Check(B.Poly() == "1*X^0 - 1*X^2", "TPoly multiplication string");

        TPoly DP = P.Diff();
        Check(DP == TPoly::FromTerms({TMember(2, 0), TMember(3, 2)}), "TPoly Diff: 1 + 2X + X^3 -> 2 + 3X^2");
        Check(EqualDouble(P.Eval(2.0), 13.0), "TPoly Eval at x = 2");

        TPoly I = TPoly::FromTerms({TMember(3, 2), TMember(-3, 2), TMember(0, 7), TMember(5, 1)});
        Check(I == TPoly(5, 1), "TPoly normalization removes zero and merges like terms");

        TPoly C = P;
        C.Clear();
        Check(C.IsZero() && C.Poly() == "0*X^0", "TPoly Clear");

        bool ok = false;
        try {
            (void)P.Element(100);
        } catch (const out_of_range&) {
            ok = true;
        }
        Check(ok, "TPoly Element throws out_of_range for invalid index");
    }
}

int main(void) {
    try {
        DemoOperations();
        TestTMember();
        TestTPoly();
        cout << "\nAll tests passed.\n";

        TPoly P = TPoly::FromTerms({TMember(1, 0), TMember(2, 1), TMember(1, 3)});
        TPoly Q = TPoly::FromTerms({TMember(5, 0), TMember(-2, 1), TMember(3, 2)});
        cout << (P - Q).Poly();
        return 0;
    } catch (const exception& e) {
        cerr << e.what() << '\n';
        return 1;
    }
}
