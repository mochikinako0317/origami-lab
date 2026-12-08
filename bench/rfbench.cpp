// SPDX-License-Identifier: GPL-2.0-or-later (built together with ReferenceFinder, which is GPL v2)
// Benchmark driver for Lang's ReferenceFinder (ext/rf-orig, default settings): builds its database and reports,
// for each target point, the best mark error among database marks of rank <= k (k = 1..6).
// usage: rfbench targets.txt > out   (targets: "x y" per line)
//        rfbench lines.txt lines > out  (targets: "x1 y1 x2 y2", two boundary points of each target line)
#define private public
#include "ReferenceFinder.h"
#undef private
#include <fstream>
#include <iostream>
#include <cmath>
using namespace std;
static void quiet(ReferenceFinder::DatabaseInfo, void*, bool&) {}
int main(int argc, char** argv) {
  ReferenceFinder::SetDatabaseFn(&quiet);
  ReferenceFinder::MakeAllMarksAndLines();
  if (argc > 2 && string(argv[2]) == "lines") {  // targets "x1 y1 x2 y2": RF's own line error (worst-case endpoint separation)
    RefContainer<RefLine>& Ls = ReferenceFinder::sBasisLines;
    cerr << "lines in database: " << Ls.size() << endl;
    ifstream f(argv[1]);
    double x1, y1, x2, y2;
    while (f >> x1 >> y1 >> x2 >> y2) {
      XYLine t(XYPt(x1, y1), XYPt(x2, y2));
      double best[8];
      for (int k = 0; k < 8; k++) best[k] = 1e9;
      for (size_t i = 0; i < Ls.size(); i++) {
        double d = Ls[i]->DistanceTo(t);
        int r = Ls[i]->mRank;
        if (r < 8 && d < best[r]) best[r] = d;
      }
      for (int k = 1; k < 8; k++) best[k] = min(best[k], best[k - 1]);
      cout << x1 << " " << y1 << " " << x2 << " " << y2;
      for (int k = 1; k <= 6; k++) cout << " " << best[k];
      cout << "\n";
    }
    return 0;
  }
  RefContainer<RefMark>& M = ReferenceFinder::sBasisMarks;
  cerr << "marks in database: " << M.size() << endl;
  ifstream f(argv[1]);
  double x, y;
  while (f >> x >> y) {
    double best[8];
    for (int k = 0; k < 8; k++) best[k] = 1e9;
    for (size_t i = 0; i < M.size(); i++) {
      double d = hypot(M[i]->p.x - x, M[i]->p.y - y);
      int r = M[i]->mRank;
      if (r < 8 && d < best[r]) best[r] = d;
    }
    for (int k = 1; k < 8; k++) best[k] = min(best[k], best[k - 1]);
    cout << x << " " << y;
    for (int k = 1; k <= 6; k++) cout << " " << best[k];
    cout << "\n";
  }
}
