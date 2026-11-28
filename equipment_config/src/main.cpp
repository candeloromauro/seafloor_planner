#include "offline/equipment_config.hpp"
#include <fstream>
#include <iostream>
#include <stdexcept>

int main(int argc, char **argv) {
    using namespace offline::equipment;
    try {
        std::filesystem::path root, vehicle, output;
        bool strict = false;
        for (int i = 1; i < argc; ++i) {
            const std::string arg = argv[i];
            if (arg == "--help") {
                std::cout << "Usage: equipment_inspect --root DIR --vehicle vehicles/NAME.json\n"
                             "                         [--resolved FILE] [--require-confirmed]\n"
                             "Exit 0: structurally valid; 1: invalid/error; 2: unconfirmed in "
                             "strict mode.\n";
                return 0;
            }
            if (arg == "--require-confirmed") {
                strict = true;
                continue;
            }
            if (arg != "--root" && arg != "--vehicle" && arg != "--resolved")
                throw std::runtime_error("Unknown option: " + arg);
            if (++i == argc)
                throw std::runtime_error("Missing value for " + arg);
            if (arg == "--root")
                root = argv[i];
            else if (arg == "--vehicle")
                vehicle = argv[i];
            else
                output = argv[i];
        }
        if (root.empty() || vehicle.empty())
            throw std::runtime_error("--root and --vehicle are required; see --help");
        const auto equipment = load_equipment(root, vehicle);
        std::cout << format_summary(equipment);
        if (!output.empty()) {
            // A report must not overwrite an equipment profile (including a
            // symlink to one). Keep generated records outside the input tree.
            const auto resolved = std::filesystem::weakly_canonical(output);
            const auto relative = resolved.lexically_relative(std::filesystem::canonical(root));
            if (relative.empty() || *relative.begin() != "..")
                throw std::runtime_error(
                    "--resolved must be outside the equipment input directory");
            std::ofstream stream(output, std::ios::binary);
            if (!stream || !(stream << resolved_json(equipment)))
                throw std::runtime_error("Could not write resolved configuration: " +
                                         output.string());
            stream.close();
            if (!stream)
                throw std::runtime_error("Could not finish writing resolved configuration");
        }
        return strict && !equipment.diagnostics.empty() ? 2 : 0;
    } catch (const std::exception &e) {
        std::cerr << "Equipment configuration error: " << e.what() << '\n';
        return 1;
    }
}
