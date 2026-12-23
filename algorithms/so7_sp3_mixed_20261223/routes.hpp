Mat intermediate(const Space &A, const Space &I, const Mat &x, const Mat &d,
                 const Space &Y, const Shape &t) {
  auto v = Y.t;
  Shape s = v;
  s.pop_back();
  Mat res(Y.n, 1);
  for (auto &b : back(v, 2, false)) {
    Mat q, z;
    for (auto &a : back(A.t, 3, true))
      if (horizontal(a, s) && horizontal(a, b)) {
        auto c = move_blocks(a, lift(a, A.t, t, true, false), 3, 2);
        int pre = coeff(c, lift(a, s, t, false, true), false);
        auto g = move_blocks(a, lift(a, s, v, false, false), 2, 2);
        int post = coeff(g, lift(a, b, v, false, false), false);
        int h = centre(pre * post);
        if (!h)
          continue;
        cout << "route " << serial(a) << " " << serial(b) << " " << pre << " "
             << post << " " << h << endl;
        cutshape = a;
        auto U = Space(b, 10), F = ideal(b, 11);
        if (!z.n) {
          z = Mat(U.n, 1);
          q = Mat(F.n, 1);
        }
        addmul(z, action(A, U, FIRST), x, h);
        addmul(q, action(I, F, FIRST), d, h);
      }
    cutshape.clear();
    if (!z.n)
      continue;
    auto U = Space(b, 10), U0 = Space(b, 9), U1 = Space(b, 11);
    auto R = ideal(b, 10), F = ideal(b, 11);
    same(mm(action(U, U1, SPLIT), z), scale(insub(F, U1, q), -1));
    auto r = action(R, F, SPLIT);
    auto left = ann(action(U0, U, SPLIT));
    Mat rhs = vstack(scale(Mat(q), -1), mm(left, z));
    auto M = vstack(r, mm(left, insub(R, U, eye(R.n))));
    cout << "section " << serial(b) << " " << rankOf(r) << " " << rankOf(left)
         << " " << rankOf(M) << endl;
    auto w = Factor(Mat(M)).kernel();
    auto in = action(ideal(b, 9), R, SPLIT);
    cout << "freedom " << serial(b) << " " << w.n << " " << rankOf(in) << " "
         << rankOf(hcat(w, in)) << endl;
    auto rr = solve(M, rhs);
    cout << "residual " << serial(b) << " " << rankOf(q) << " " << rankOf(rr)
         << endl;
    res.view().plus(cup(R, Y, rr));
  }
  return res;
}
