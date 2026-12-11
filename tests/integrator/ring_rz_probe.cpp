// SPDX-License-Identifier: GPL-3.0-only
#include "fieldsolver/utils/RingRZFieldProvider.h"
#include <iomanip>
#include <iostream>
int main(int argc, char** argv) {
    if (argc != 2)
        return 2;
    try {
        RingRZFieldProvider p(argv[1]);
        std::cout << std::setprecision(17);
        double x, y, z;
        while (std::cin >> x >> y >> z) {
            try {
                auto E = p.get_E({x, y, z});
                std::cout << "OK " << p.get_phi({x, y, z}) << ' ' << E.x << ' ' << E.y << ' ' << E.z
                          << '\n';
            } catch (const std::exception& e) {
                std::cout << "ERROR " << e.what() << '\n';
            }
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
