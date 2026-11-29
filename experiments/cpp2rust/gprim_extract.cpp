// Self-contained extract of netgen gprim code (geomobjects.hpp, geomops.hpp,
// geomfuncs.hpp/.cpp, geom2d.cpp), with ngcore dependencies removed.
// Used to evaluate cpp2rust translation quality and performance.
#include <cmath>
#include <cstdio>

namespace netgen {

template <class T> inline T sqr(const T a) { return a * a; }

template <int D, typename T = double> class Vec;
template <int D, typename T = double> class Point;

template <int D, typename T> class Point {
protected:
  T x[D];

public:
  Point() { ; }
  Point(T ax, T ay) { x[0] = ax; x[1] = ay; }
  Point(T ax, T ay, T az) { x[0] = ax; x[1] = ay; x[2] = az; }
  T &operator()(int i) { return x[i]; }
  const T &operator()(int i) const { return x[i]; }
};

template <int D, typename T> class Vec {
protected:
  T x[D];

public:
  Vec() { ; }
  Vec(T ax) { for (int i = 0; i < D; i++) x[i] = ax; }
  Vec(T ax, T ay) { x[0] = ax; x[1] = ay; }
  Vec(T ax, T ay, T az) { x[0] = ax; x[1] = ay; x[2] = az; }
  T &operator()(int i) { return x[i]; }
  const T &operator()(int i) const { return x[i]; }

  T Length2() const {
    T l = 0;
    for (int i = 0; i < D; i++) l += x[i] * x[i];
    return l;
  }
  T Length() const { return std::sqrt(Length2()); }

  Vec &Normalize() {
    T l = Length();
    if (l != 0)
      for (int i = 0; i < D; i++) x[i] /= l;
    return *this;
  }
};

template <int H, int W = H, typename T = double> class Mat {
protected:
  T x[H * W];

public:
  Mat() { ; }
  Mat &operator=(const T &s) {
    for (int i = 0; i < H * W; i++) x[i] = s;
    return *this;
  }
  T &operator()(int i, int j) { return x[i * W + j]; }
  const T &operator()(int i, int j) const { return x[i * W + j]; }
};

// geomops.hpp
template <int D, typename T>
inline Vec<D, T> operator+(Vec<D, T> a, Vec<D, T> b) {
  Vec<D, T> res;
  for (int i = 0; i < D; i++) res(i) = a(i) + b(i);
  return res;
}
template <int D, typename T>
inline Point<D, T> operator+(Point<D, T> a, Vec<D, T> b) {
  Point<D, T> res;
  for (int i = 0; i < D; i++) res(i) = a(i) + b(i);
  return res;
}
template <int D, typename T>
inline Vec<D, T> operator-(Point<D, T> a, Point<D, T> b) {
  Vec<D, T> res;
  for (int i = 0; i < D; i++) res(i) = a(i) - b(i);
  return res;
}
template <int D, typename T>
inline Vec<D, T> operator*(T s, Vec<D, T> b) {
  Vec<D, T> res;
  for (int i = 0; i < D; i++) res(i) = s * b(i);
  return res;
}
template <int D> inline double operator*(Vec<D> a, Vec<D> b) {
  double sum = 0;
  for (int i = 0; i < D; i++) sum += a(i) * b(i);
  return sum;
}

// geomfuncs.hpp
template <int D>
inline double Dist2(const Point<D> &a, const Point<D> &b) {
  return (a - b).Length2();
}
template <typename T> inline Vec<3, T> Cross(Vec<3, T> v1, Vec<3, T> v2) {
  return Vec<3, T>(v1(1) * v2(2) - v1(2) * v2(1),
                   v1(2) * v2(0) - v1(0) * v2(2),
                   v1(0) * v2(1) - v1(1) * v2(0));
}

// geomfuncs.cpp
double Det(const Mat<3, 3> &m) {
  return m(0, 0) * m(1, 1) * m(2, 2) + m(1, 0) * m(2, 1) * m(0, 2) +
         m(2, 0) * m(0, 1) * m(1, 2) - m(0, 0) * m(2, 1) * m(1, 2) -
         m(1, 0) * m(0, 1) * m(2, 2) - m(2, 0) * m(1, 1) * m(0, 2);
}

void CalcInverse(const Mat<3, 3> &m, Mat<3, 3> &inv) {
  double det = Det(m);
  if (det == 0) {
    inv = 0;
    return;
  }
  double idet = 1.0 / det;
  inv(0, 0) = idet * (m(1, 1) * m(2, 2) - m(1, 2) * m(2, 1));
  inv(1, 0) = -idet * (m(1, 0) * m(2, 2) - m(1, 2) * m(2, 0));
  inv(2, 0) = idet * (m(1, 0) * m(2, 1) - m(1, 1) * m(2, 0));
  inv(0, 1) = -idet * (m(0, 1) * m(2, 2) - m(0, 2) * m(2, 1));
  inv(1, 1) = idet * (m(0, 0) * m(2, 2) - m(0, 2) * m(2, 0));
  inv(2, 1) = -idet * (m(0, 0) * m(2, 1) - m(0, 1) * m(2, 0));
  inv(0, 2) = idet * (m(0, 1) * m(1, 2) - m(0, 2) * m(1, 1));
  inv(1, 2) = -idet * (m(0, 0) * m(1, 2) - m(0, 2) * m(1, 0));
  inv(2, 2) = idet * (m(0, 0) * m(1, 1) - m(0, 1) * m(1, 0));
}

// geom2d.cpp
double Fastatan2(double x, double y) {
  if (y > 0) {
    if (x > 0)
      return y / (x + y);
    else
      return 1 - x / (y - x);
  } else if (y < 0) {
    if (x < 0)
      return 2 + y / (x + y);
    else
      return 3 - x / (y - x);
  } else {
    if (x >= 0)
      return 0;
    else
      return 2;
  }
}

// Circumcenter of a triangle in 3D (pattern used in delaunay.cpp)
Point<3> CalcTriangleCenter(const Point<3> &p1, const Point<3> &p2,
                            const Point<3> &p3) {
  Vec<3> a = p2 - p1;
  Vec<3> b = p3 - p1;
  Vec<3> n = Cross(a, b);
  double nn = n * n;
  if (nn == 0) return p1;
  Vec<3> r = (1.0 / (2.0 * nn)) *
             ((b * b) * Cross(n, a) + (a * a) * Cross(b, n));
  return p1 + r;
}

} // namespace netgen

using namespace netgen;

static unsigned int seed = 12345;
double rnd() {
  seed = seed * 1103515245u + 12345u;
  return double((seed >> 8) & 0xffff) / 65536.0;
}

int main() {
  double checksum = 0;
  const int N = 2000000;
  for (int k = 0; k < N; k++) {
    Point<3> p1(rnd(), rnd(), rnd());
    Point<3> p2(rnd(), rnd(), rnd());
    Point<3> p3(rnd(), rnd(), rnd());
    Point<3> c = CalcTriangleCenter(p1, p2, p3);
    checksum += Dist2(c, p1) * 1e-6;

    Mat<3, 3> m, inv;
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++) m(i, j) = rnd() + (i == j ? 1.0 : 0.0);
    CalcInverse(m, inv);
    checksum += inv(0, 0) + Det(m);

    Vec<3> v(rnd() - 0.5, rnd() - 0.5, rnd() - 0.5);
    v.Normalize();
    checksum += Fastatan2(v(0), v(1));
  }
  printf("checksum = %.10f\n", checksum);
  return 0;
}
