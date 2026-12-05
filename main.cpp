#include "pipeline/orbit_fit_runner.hpp"

#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>

int main(int argc, char** argv) {
    int maximumIterations = 10;

    for (int i = 1; i < argc; ++i) {
        const std::string argument = argv[i];
        if (argument == "--max-iterations") {
            if (i + 1 >= argc) {
                std::cerr << "После --max-iterations необходимо указать число от 1 до 10\n";
                return 2;
            }
            try {
                maximumIterations = std::stoi(argv[++i]);
            } catch (const std::exception&) {
                std::cerr << "Некорректное число итераций\n";
                return 2;
            }
        } else {
            std::cerr << "Неизвестный аргумент: " << argument << "\n"
                      << "Использование: messenger_pipeline [--max-iterations 10]\n";
            return 2;
        }
    }

    try {
        std::filesystem::create_directories("results");
        std::cout << "\n========== MESSENGER: ПОЛНОЕ РЕШЕНИЕ =========="
                  << std::endl;
        return pipeline::runOrbitFit(maximumIterations);
    } catch (const std::exception& error) {
        std::cerr << "ERROR: " << error.what() << '\n';
        return 1;
    }
}
