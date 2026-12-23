// Use the complete diagonal tensor space, including nonproducts.
      if (y == 12 && (serial(t) == "GBBBB" || serial(t) == "HBBBB")) {
        Shape s = t;
        --s.front();
        Paths q(s, 0);
        auto source = q.spaces(y);
        const int n = size_of(source);
        auto I = scatter(eye(n), source);
        auto Z = zeros(space, n);
        multiply(q, p, y, 1, 0, I, Z);
        Mat A = gather(Z);
        Mat B = mm(A, gather(basis.at({s, y})));
        cout << "append " << serial(t) << " " << n << " " << h << " "
             << M.n << " " << Factor(Mat(A)).r << " " << Factor(Mat(B)).r
             << " " << Factor(hcat(M, A)).r << "\n";
      }
