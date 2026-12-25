Mat on(const Space &x, const Space &y, Mode how, View vec) {
  Mat M(y.n, vec.n);
  assert(vec.m == x.n);
  assert(degree(x.t) - x.y == degree(y.t) - y.y + 1);
  for (auto &job : work(how, degree(x.t) - x.y, x.y)) {
    auto a = groupby(x, job.from, job.nin), b = groupby(y, job.to, job.nout);
    long long terms = 0;
    for (auto &[key, I] : a) {
      if (!b.count(key))
        continue;
      auto &O = b.at(key);
      map<Combo, Mat> basis;
      for (auto &[p, B] : I) {
        for (auto &[u, g] : B) {
          auto input = readBlock(*g, vec);
          if (!input.any())
            continue;
          auto &raw = piece(u, how, job.kind);
          auto F = pulled(p, u, job.nin);
          if (F.n)
            input = mm(F, input);
          for (auto &[q, C] : O) {
            Q v = angular(p, q, how, job, 0);
            Q w = job.kind == 2 ? angular(p, q, how, job, 1) : 0;
            if (!v && !w)
              continue;
            for (int k = 0; k <= (job.kind != 0); k++) {
              Q f = v;
              if (job.kind == 1)
                f = centre(f * (k ? -8 : -4) * inv(3));
              if (job.kind == 2)
                f = centre(f * (k ? 2 : 1) * inv(3) + w * (k ? 1 : 2));
              f = centre(f * job.times * (job.kind == 2 ? triple_sign : 1));
              for (auto &[z, coef] : (k ? raw.b : raw.a)) {
                auto ix = C.find(z);
                if (ix == C.end())
                  continue;
                auto [pos, added] = basis.try_emplace({q, z});
                if (added)
                  pos->second = pushed(q, z, job.nout);
                auto h = ix->second;
                assert(h->mix.size() == 1 && h->mix.front().second == 1);
                addmul(M.row(h->mix.front().first, h->n), pos->second, input,
                       centre(coef * f));
                terms++;
              }
            }
          }
        }
      }
    }
    cout << "terms " << serial(job.from) << " " << job.kind << " " << terms
         << " cpu " << now() << " rss " << resident() << endl;
  }
  return M;
}
