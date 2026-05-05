#ifndef UPOLY_H
#define UPOLY_H

#include <cstddef>
#include <deque>
#include <initializer_list>
#include <iosfwd>
#include <string>

using namespace std;

class TMember {
private:
    int c;
    int d;

    string Get(void) const;
    static void CheckDegree(int nd);
    void Invar(void);

public:
    TMember(int nc = 0, int nd = 0);
    TMember(const TMember& P) = default;

    int Coeff(void) const;
    int Degree(void) const;

    void Coeff(int nc);
    void Degree(int nd);

    bool operator==(const TMember& T) const;
    bool operator!=(const TMember& T) const;
    TMember operator-(void) const;

    TMember Diff(void) const;
    double Eval(double r) const;
    string Member(void) const;
};

ostream& operator<<(ostream& out, const TMember& M);

class TPoly {
private:
    deque<TMember> members;

    string Get(void) const;
    const TMember& GetMember(size_t i) const;
    //приведение подобных
    void Likeness(void);
    void RemoveZero(void);
    //приведение одночлена к нормальному виду
    void Invar(void);
    //умножение полинома на один одночлен
    TPoly MulNum(const TMember& Num) const;

public:
    TPoly(int nc = 0, int nd = 0);
    TPoly(initializer_list<TMember> P);
    TPoly(const TPoly& P) = default;

    static TPoly FromTerms(initializer_list<TMember> P);

    size_t Count(void) const;
    bool IsZero(void) const;

    int Degree(void) const;
    int Coeff(int nd) const;
    void Clear(void);
    double Eval(double x) const;

    TPoly operator-(void) const;
    TPoly Diff(void) const;
    TPoly operator+(const TPoly& T) const;
    TPoly operator-(const TPoly& T) const;
    TPoly operator*(const TPoly& B) const;

    const TMember& Element(size_t i) const;
    const TMember& operator[](size_t i) const;

    bool operator==(const TPoly& T) const;
    bool operator!=(const TPoly& T) const;

    TPoly& AddTerm(int nc, int nd);
    string Poly(void) const;
};

ostream& operator<<(ostream& out, const TPoly& P);

#endif
