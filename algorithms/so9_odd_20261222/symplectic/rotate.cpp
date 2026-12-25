// The second substitution within the pure two-pair summand.
#include "paired.hpp"
int main(int argc, char **argv) {
  input("local.tab");
  directory = "part2";
  readins();
  for (auto &it : filesystem::directory_iterator(directory)) {
    auto f = it.path().filename().string();
    if (!f.ends_with("-0.base"))
      continue;
    auto t = part(f.substr(0, f.find('-')));
    if (degree(t) == 16)
      lower[{t, 0}] = eye(readplane(t, 0).h());
  }
  for (int i = 1; i < argc; i++)
    test(part(argv[i]), 1);
}
