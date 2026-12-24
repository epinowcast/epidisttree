# The four headers' folders, from a checkout of primarycensored in `pc`:
# `base` as it is, `lcdf` with a C++ gamma_lcdf_logx(), `both` with a C++
# gamma_lcdf_lccdf_logx() too. `pc-new` is the package with the last.
set -e
for v in base lcdf both; do mkdir -p h/$v; cp -r pc/inst/include/. h/$v/; done
for v in lcdf both; do
  cp inst/dev/gamma-cpp/gamma_lcdf.hpp h/$v/primarycensored/
  sed -i 's|#include "primarycensored/exptilt.hpp"|&\n#include "primarycensored/gamma_lcdf.hpp"|' h/$v/primarycensored.hpp
  grep -q gamma_lcdf.hpp h/$v/primarycensored.hpp
done
sed -i '1i #define PRIMARYCENSORED_NO_LCCDF 1' h/lcdf/primarycensored.hpp
cp -r pc pc-new; cp -r h/both/. pc-new/inst/include/
sed -i 's|^    "primarycensored_tilt_pair"$|    "primarycensored_tilt_pair",\n    "gamma_lcdf_logx",\n    "gamma_lcdf_lccdf_logx"|' pc-new/R/pcd-stan-tools.R
grep -A8 "^.pcd_cpp_functions" pc-new/R/pcd-stan-tools.R
