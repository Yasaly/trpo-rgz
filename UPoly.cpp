#include "UPoly.h"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>

void TMember::CheckDegree(int nd) {
    if (nd < 0) {
        throw invalid_argument("Degree must be non-negative");
    }
}

void TMember::Invar(void) {
    if (c == 0) {
        d = 0;
    }
}

string TMember::Get(void) const {
    ostringstream out;
    out << c << "*X^" << d;
    return out.str();
}

TMember::TMember(int nc, int nd) : c(nc), d(nd) {
    CheckDegree(nd);
    Invar();
}

int TMember::Coeff(void) const {
    return c;
}

int TMember::Degree(void) const {
    return d;
}

void TMember::Coeff(int nc) {
    c = nc;
    Invar();
}

void TMember::Degree(int nd) {
    CheckDegree(nd);
    d = nd;
    Invar();
}

bool TMember::operator==(const TMember& T) const {
    return c == T.c && d == T.d;
}

bool TMember::operator!=(const TMember& T) const {
    return !(*this == T);
}

TMember TMember::operator-(void) const {
    return TMember(-c, d);
}

TMember TMember::Diff(void) const {
    if (c == 0 || d == 0) {
        return TMember();
    }
    return TMember(c * d, d - 1);
}

double TMember::Eval(double r) const {
    return static_cast<double>(c) * pow(r, d);
}

string TMember::Member(void) const {
    return Get();
}

ostream& operator<<(ostream& out, const TMember& M) {
    out << M.Member();
    return out;
}

const TMember& TPoly::GetMember(size_t i) const {
    if (i >= members.size()) {
        throw out_of_range("Polynomial member index is out of range");
    }
    return members[i];
}

void TPoly::RemoveZero(void) {
    members.erase(
        remove_if(members.begin(), members.end(), [](const TMember& M) {
            return M.Coeff() == 0;
        }),
        members.end()
    );
}

void TPoly::Likeness(void) {
    if (members.empty()) {
        return;
    }

    sort(members.begin(), members.end(), [](const TMember& A, const TMember& B) {
        return A.Degree() < B.Degree();
    });

    deque<TMember> P;
    for (const TMember& M : members) {
        if (!P.empty() && P.back().Degree() == M.Degree()) {
            int nc = P.back().Coeff() + M.Coeff();
            if (nc == 0) {
                P.pop_back();
            } else {
                P.back().Coeff(nc);
            }
        } else {
            P.push_back(M);
        }
    }

    members = move(P);
}

void TPoly::Invar(void) {
    RemoveZero();
    Likeness();
    RemoveZero();
}

string TPoly::Get(void) const {
    if (members.empty()) {
        return "0*X^0";
    }

    ostringstream out;
    for (size_t i = 0; i < members.size(); ++i) {
        int nc = members[i].Coeff();
        int nd = members[i].Degree();

        if (i == 0) {
            out << nc << "*X^" << nd;
        } else if (nc < 0) {
            out << " - " << -nc << "*X^" << nd;
        } else {
            out << " + " << nc << "*X^" << nd;
        }
    }
    return out.str();
}

TPoly TPoly::MulNum(const TMember& Num) const {
    TPoly R;
    for (const TMember& M : members) {
        R.members.emplace_back(M.Coeff() * Num.Coeff(), M.Degree() + Num.Degree());
    }
    R.Invar();
    return R;
}

TPoly::TPoly(int nc, int nd) {
    TMember Num(nc, nd);
    if (Num.Coeff() != 0) {
        members.push_back(Num);
    }
    Invar();
}

TPoly::TPoly(initializer_list<TMember> P) {
    for (const TMember& M : P) {
        if (M.Coeff() != 0) {
            members.push_back(M);
        }
    }
    Invar();
}

TPoly TPoly::FromTerms(initializer_list<TMember> P) {
    return TPoly(P);
}

size_t TPoly::Count(void) const {
    return members.size();
}

bool TPoly::IsZero(void) const {
    return members.empty();
}

int TPoly::Degree(void) const {
    if (members.empty()) {
        return 0;
    }
    return members.back().Degree();
}

int TPoly::Coeff(int nd) const {
    if (nd < 0) {
        throw invalid_argument("Degree must be non-negative");
    }

    for (const TMember& M : members) {
        if (M.Degree() == nd) {
            return M.Coeff();
        }
        if (M.Degree() > nd) {
            break;
        }
    }
    return 0;
}

void TPoly::Clear(void) {
    members.clear();
}

double TPoly::Eval(double x) const {
    double r = 0.0;
    for (const TMember& M : members) {
        r += M.Eval(x);
    }
    return r;
}

TPoly TPoly::operator-(void) const {
    TPoly R;
    for (const TMember& M : members) {
        R.members.push_back(-M);
    }
    R.Invar();
    return R;
}

TPoly TPoly::Diff(void) const {
    TPoly R;
    for (const TMember& M : members) {
        TMember D = M.Diff();
        if (D.Coeff() != 0) {
            R.members.push_back(D);
        }
    }
    R.Invar();
    return R;
}

TPoly TPoly::operator+(const TPoly& T) const {
    TPoly R(*this);
    for (const TMember& M : T.members) {
        R.members.push_back(M);
    }
    R.Invar();
    return R;
}

TPoly TPoly::operator-(const TPoly& T) const {
    return *this + (-T);
}

TPoly TPoly::operator*(const TPoly& B) const {
    TPoly R;
    for (const TMember& M : B.members) {
        TPoly P = MulNum(M);
        R = R + P;
    }
    R.Invar();
    return R;
}

const TMember& TPoly::Element(size_t i) const {
    return GetMember(i);
}

const TMember& TPoly::operator[](size_t i) const {
    return GetMember(i);
}

bool TPoly::operator==(const TPoly& T) const {
    return members == T.members;
}

bool TPoly::operator!=(const TPoly& T) const {
    return !(*this == T);
}

TPoly& TPoly::AddTerm(int nc, int nd) {
    TMember M(nc, nd);
    if (M.Coeff() != 0) {
        members.push_back(M);
    }
    Invar();
    return *this;
}

string TPoly::Poly(void) const {
    return Get();
}

ostream& operator<<(ostream& out, const TPoly& P) {
    out << P.Poly();
    return out;
}
