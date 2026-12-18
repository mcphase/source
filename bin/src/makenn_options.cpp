
#include "makenn_options.hpp"

#include <iostream>
#include <sstream>
#include <stdexcept>
#include <cstdlib>
#include <cmath>
#include <cctype>
#include <limits>
#include <algorithm>

namespace makenn
{

namespace
{

// ============================================================
// Error handling
// ============================================================

void error(const std::string &message)
{
    throw std::runtime_error(message);
}


// ============================================================
// Numerical expression parser
//
// Supports:
//   +  -  *  /  ^
//   exp(), sqrt(), sin(), cos()
//   pi
//
// Also accepts x as multiplication, as in the Perl program.
// ============================================================

class ExpressionParser
{
public:

    explicit ExpressionParser(const std::string &expression)
        : text(expression), pos(0)
    {
    }

    double evaluate()
    {
        double value = parseExpression();

        skipSpaces();

        if (pos != text.size())
            error("Invalid numerical expression: " + text);

        if (!std::isfinite(value))
            error("Non-finite result in expression: " + text);

        return value;
    }

private:

    const std::string &text;
    std::size_t pos;

    void skipSpaces()
    {
        while (pos < text.size() &&
               std::isspace(static_cast<unsigned char>(text[pos])))
            ++pos;
    }

    bool consume(char c)
    {
        skipSpaces();

        if (pos < text.size() && text[pos] == c)
        {
            ++pos;
            return true;
        }

        return false;
    }

    bool consumeWord(const std::string &word)
    {
        skipSpaces();

        if (text.compare(pos, word.size(), word) == 0)
        {
            pos += word.size();
            return true;
        }

        return false;
    }

    double parseExpression()
    {
        double value = parseTerm();

        while (true)
        {
            if (consume('+'))
                value += parseTerm();
            else if (consume('-'))
                value -= parseTerm();
            else
                break;
        }

        return value;
    }

    double parseTerm()
    {
        double value = parseUnary();

        while (true)
        {
            if (consume('*') || consume('x'))
            {
                value *= parseUnary();
            }
            else if (consume('/'))
            {
                double denominator = parseUnary();

                if (denominator == 0.0)
                    error("Division by zero in expression: " + text);

                value /= denominator;
            }
            else
                break;
        }

        return value;
    }

    double parseUnary()
    {
        if (consume('+'))
            return parseUnary();

        if (consume('-'))
            return -parseUnary();

        return parsePower();
    }

    double parsePower()
    {
        double base = parsePrimary();

        if (consume('^'))
        {
            double exponent = parseUnary();
            base = std::pow(base, exponent);
        }

        return base;
    }

    double parsePrimary()
    {
        skipSpaces();

        if (consume('('))
        {
            double value = parseExpression();

            if (!consume(')'))
                error("Missing ')' in expression: " + text);

            return value;
        }

        if (pos >= text.size())
            error("Unexpected end of expression: " + text);

        if (std::isdigit(static_cast<unsigned char>(text[pos])) ||
            text[pos] == '.')
        {
            return parseNumber();
        }

        if (std::isalpha(static_cast<unsigned char>(text[pos])))
        {
            return parseFunction();
        }

        error("Unexpected character in expression: " + text);
        return 0.0;
    }

    double parseNumber()
    {
        skipSpaces();

        const char *begin = text.c_str() + pos;
        char *end = 0;

        double value = std::strtod(begin, &end);

        if (end == begin)
            error("Invalid number in expression: " + text);

        pos += static_cast<std::size_t>(end - begin);

        return value;
    }

    double parseFunction()
    {
        skipSpaces();

        std::size_t start = pos;

        while (pos < text.size() &&
               std::isalpha(static_cast<unsigned char>(text[pos])))
            ++pos;

        std::string name = text.substr(start, pos - start);

        if (name == "pi" || name == "PI")
            return 4.0 * std::atan(1.0);

        if (!consume('('))
            error("Unknown function or constant '" + name +
                  "' in expression: " + text);

        double argument = parseExpression();

        if (!consume(')'))
            error("Missing ')' after function " + name);

        if (name == "exp")
            return std::exp(argument);

        if (name == "sqrt")
        {
            if (argument < 0.0)
                error("sqrt() of negative number");

            return std::sqrt(argument);
        }

        if (name == "sin")
            return std::sin(argument);

        if (name == "cos")
            return std::cos(argument);

        error("Unsupported function '" + name + "'");
        return 0.0;
    }
};


// ============================================================
// Argument helpers
// ============================================================

bool startsWithDash(const std::string &s)
{
    return !s.empty() && s[0] == '-';
}

bool isOption(const std::string &s)
{
    // Negative numbers are arguments, not options.
    if (s.size() > 1 && s[0] == '-' &&
        (std::isdigit(static_cast<unsigned char>(s[1])) ||
         s[1] == '.'))
        return false;

    return startsWithDash(s);
}

std::string optionName(const std::string &arg)
{
    std::size_t equal = arg.find('=');

    if (equal != std::string::npos)
        return arg.substr(0, equal);

    return arg;
}

std::string optionalFilename(
    int &i,
    int argc,
    char **argv,
    const std::string &option)
{
    std::string result;

    std::size_t equal = option.find('=');

    if (equal != std::string::npos)
    {
        result = option.substr(equal + 1);
    }
    else if (i + 1 < argc && !isOption(argv[i + 1]))
    {
        result = argv[++i];
    }

    return result;
}

void requireArguments(
    int &i,
    int argc,
    char **argv,
    int count,
    const std::string &option,
    std::vector<std::string> &destination)
{
    destination.clear();

    for (int n = 0; n < count; ++n)
    {
        if (i + 1 >= argc || isOption(argv[i + 1]))
        {
            error("Insufficient arguments for " + option);
        }

        destination.push_back(argv[++i]);
    }
}

bool anyDerivative(const InteractionOptions &o)
{
    return o.djdx || o.djdy || o.djdz ||
           o.djdeps1 || o.djdeps2 || o.djdeps3 ||
           o.djdeps4 || o.djdeps5 || o.djdeps6;
}

} // anonymous namespace


// ============================================================
// Numerical expression evaluation
// ============================================================

double CommandLine::evaluateExpression(
    const std::string &expression)
{
    if (expression.empty())
        error("Empty numerical expression");

    return ExpressionParser(expression).evaluate();
}


// ============================================================
// Command-line validation
// ============================================================

void CommandLine::validate(Options &options)
{
    InteractionOptions &o = options.interaction;

    if (!std::isfinite(options.rmax) || options.rmax <= 0.0)
        error("Maximum distance rmax must be positive");

    if (options.geometry == Geometry::Cylinder)
{
    if (!std::isfinite(options.cylinderDiameter) ||
        options.cylinderDiameter <= 0.0)
    {
        error("Cylinder diameter must be positive and finite");
    }

    if (!std::isfinite(options.cylinderLength) ||
        options.cylinderLength <= 0.0)
    {
        error("Cylinder length must be positive and finite");
    }
}

    // Derivative options are mutually exclusive.

    int derivativeCount = 0;

    if (o.djdx) ++derivativeCount;
    if (o.djdy) ++derivativeCount;
    if (o.djdz) ++derivativeCount;

    if (o.djdeps1) ++derivativeCount;
    if (o.djdeps2) ++derivativeCount;
    if (o.djdeps3) ++derivativeCount;
    if (o.djdeps4) ++derivativeCount;
    if (o.djdeps5) ++derivativeCount;
    if (o.djdeps6) ++derivativeCount;

    if (derivativeCount > 1)
    {
        error("djdx, djdy, djdz and djdeps1-6 are "
              "exclusive options and cannot be used together");
    }

    // Derivatives cannot be combined with bvk or cfph.

    if (anyDerivative(o) && (o.bvkEnabled || o.cfphEnabled))
    {
        error("Derivatives cannot be used with -bvk or -cfph");
    }

    // Output extension.

    options.outputExtension = ".j";

    if (o.djdx)    options.outputExtension = ".djdx";
    if (o.djdy)    options.outputExtension = ".djdy";
    if (o.djdz)    options.outputExtension = ".djdz";

    if (o.djdeps1) options.outputExtension = ".djdeps1";
    if (o.djdeps2) options.outputExtension = ".djdeps2";
    if (o.djdeps3) options.outputExtension = ".djdeps3";
    if (o.djdeps4) options.outputExtension = ".djdeps4";
    if (o.djdeps5) options.outputExtension = ".djdeps5";
    if (o.djdeps6) options.outputExtension = ".djdeps6";

    // Validate RKKY nesting argument count.
    // Format: A h1 k1 l1 [h2 k2 l2 ...].

    if (!o.rkkynest.empty())
    {
        if (o.rkkynest.size() < 4 ||
            (o.rkkynest.size() - 1) % 3 != 0)
        {
            error("-rkkynest requires A followed by groups of h k l");
        }
    }

    // Only one exchange parametrization may be selected.

    int models = 0;

    if (!o.rkky.empty())       ++models;
    if (!o.rkky3d.empty())     ++models;
    if (!o.rkkz.empty())       ++models;
    if (!o.rkkz3d.empty())     ++models;
    if (!o.rkkynest.empty())   ++models;
    if (!o.kaneyoshi.empty())  ++models;
    if (!o.kaneyoshi3d.empty())++models;

    if (models > 1)
        error("Only one exchange parametrization may be selected");

    // Table interaction options are mutually exclusive.
    // This is a deliberate safety check for the C++ implementation.

    int tables = 0;

    if (o.eEnabled)  ++tables;
    if (o.fEnabled)  ++tables;
    if (o.dmEnabled) ++tables;
    if (o.jpEnabled) ++tables;

    if (tables > 1)
        error("Only one interaction table option may be selected");

    if (models > 0 && tables > 0)
        error("Exchange parametrization and interaction table "
              "options cannot be combined");

    
    if (o.cfphEnabled &&
        (models > 0 || tables > 0))
        error("-cfph cannot be combined with exchange or table models");
    
    if (o.cfphr && !o.cfphEnabled)
    {
        error("-r can only be used together with -cfph");
    }

    if (o.bvkEnabled &&
        (o.cfphEnabled || models > 0 || tables > 0))
    {
        error("-bvk cannot be combined with -cfph, "
              "exchange parametrizations or interaction tables");
    }
}


// ============================================================
// Command-line parser
// ============================================================

Options CommandLine::parse(int argc, char **argv)
{
    Options options;

    if (argc < 2)
    {
        printUsage(argv[0]);
        error("Missing command-line arguments");
    }

    int i = 1;

    // --------------------------------------------------------
    // Geometry
    // --------------------------------------------------------

    if (std::string(argv[i]) == "-cylinder")
    {
        options.geometry = Geometry::Cylinder;

        if (i + 2 >= argc)
            error("-cylinder requires diameter and length");

        options.cylinderDiameter =
            evaluateExpression(argv[++i]);

        options.cylinderLength =
            evaluateExpression(argv[++i]);

        ++i;
    }

    // --------------------------------------------------------
    // Maximum neighbour distance
    // --------------------------------------------------------

    if (i >= argc)
        error("Missing maximum distance rmax");

    options.rmaxExpression = argv[i];
    options.rmax = evaluateExpression(options.rmaxExpression);

    ++i;

    // --------------------------------------------------------
    // Interaction options
    // --------------------------------------------------------

    InteractionOptions &o = options.interaction;

    while (i < argc)
    {
        std::string arg = argv[i];
        std::string name = optionName(arg);

        if (name == "-rkky")
        {
            requireArguments(i, argc, argv, 2, name, o.rkky);
        }
        else if (name == "-rkky3d")
        {
            requireArguments(i, argc, argv, 4, name, o.rkky3d);
        }
        else if (name == "-rkkz")
        {
            requireArguments(i, argc, argv, 2, name, o.rkkz);
        }
        else if (name == "-rkkz3d")
        {
            requireArguments(i, argc, argv, 4, name, o.rkkz3d);
        }
        else if (name == "-rkkynest")
        {
            o.rkkynest.clear();

            while (i + 1 < argc && !isOption(argv[i + 1]))
                o.rkkynest.push_back(argv[++i]);

            if (o.rkkynest.size() < 4)
                error("-rkkynest requires at least four arguments");
        }
        else if (name == "-kaneyoshi")
        {
            requireArguments(i, argc, argv, 3, name, o.kaneyoshi);
        }
        else if (name == "-kaneyoshi3d")
        {
            requireArguments(i, argc, argv, 5, name, o.kaneyoshi3d);
        }
        else if (name == "-bvk")
        {
            o.bvkEnabled = true;
            o.bvk = optionalFilename(i, argc, argv, arg);
        }
        else if (name == "-cfph")
        {
            o.cfphEnabled = true;
            o.cfph = optionalFilename(i, argc, argv, arg);
        }
        else if (name == "-e")
        {
            o.eEnabled = true;
            o.e = optionalFilename(i, argc, argv, arg);
        }
        else if (name == "-f")
        {
            o.fEnabled = true;
            o.f = optionalFilename(i, argc, argv, arg);
        }
        else if (name == "-jp")
        {
            o.jpEnabled = true;
            o.jp = optionalFilename(i, argc, argv, arg);
        }
        else if (name == "-dm")
        {
            o.dmEnabled = true;
            o.dm = optionalFilename(i, argc, argv, arg);
        }
        else if (name == "-d")
        {
            o.distances = true;
        }
        else if (name == "-v")
        {
            o.verbose = true;
        }
        else if (name == "-npc")
        {
            o.npc = true;
        }
        else if (name == "-nm")
        {
            o.nm = true;
        }
        else if (name == "-r")
        {
            o.cfphr = true;
        }
        else if (name == "-q")
        {
            o.quadrupolar = true;
        }
        else if (name == "-rfunc")
        {
            o.rfunc = true;
        }
        else if (name == "-djdx")
        {
            o.djdx = true;
        }
        else if (name == "-djdy")
        {
            o.djdy = true;
        }
        else if (name == "-djdz")
        {
            o.djdz = true;
        }
        else if (name == "-djdeps1")
        {
            o.djdeps1 = true;
        }
        else if (name == "-djdeps2")
        {
            o.djdeps2 = true;
        }
        else if (name == "-djdeps3")
        {
            o.djdeps3 = true;
        }
        else if (name == "-djdeps4")
        {
            o.djdeps4 = true;
        }
        else if (name == "-djdeps5")
        {
            o.djdeps5 = true;
        }
        else if (name == "-djdeps6")
        {
            o.djdeps6 = true;
        }
        else
        {
            error("Unknown option or unexpected argument: " + arg);
        }

        ++i;
    }

    validate(options);

    return options;
}


// ============================================================
// Usage information
// ============================================================

void CommandLine::printUsage(const char *program)
{
    std::cout
        << "\n"
        << "makenn C++ - McPhase 6.1\n"
        << "Create neighbour and interaction tables from mcphas.j\n"
        << "\n"
        << "Usage:\n"
        << "  " << program << " [-cylinder diameter length] rmax [options]\n"
        << "\n"
        << "Geometry:\n"
        << "  Default: spherical geometry\n"
        << "  -cylinder d l       Cylindrical geometry\n"
        << "\n"
        << "Exchange parametrizations:\n"
        << "  -rkky A kf\n"
        << "  -rkky3d A kx ky kz\n"
        << "  -rkkz A kf\n"
        << "  -rkkz3d A kx ky kz\n"
        << "  -rkkynest A h1 k1 l1 [h2 k2 l2 ...]\n"
        << "  -kaneyoshi A D alpha\n"
        << "  -kaneyoshi3d A Dx Dy Dz alpha\n"
        << "\n"
        << "Interaction tables:\n"
        << "  -e [filename]       Isotropic distance-dependent exchange\n"
        << "  -f [filename]       Isotropic position-dependent exchange\n"
        << "  -dm [filename]      Dzyaloshinskii-Moriya interaction\n"
        << "  -jp [filename]      Jp interaction\n"
        << "\n"
        << "Phonon interactions:\n"
        << "  -bvk [filename]     Born-von Karman model\n"
        << "  -cfph [filename]    Crystal-field phonon interaction\n"
        << "  -r                  Replace magnetic SIPF files (with -cfph)\n"
        << "\n"
        << "Other options:\n"
        << "  -q                  Quadrupolar interaction\n"
        << "  -d                  Write neighbour distances\n"
        << "  -npc                Do not keep point-charge files\n"
        << "  -nm                 Disable new neighbour method\n"
        << "  -rfunc              Write radial interaction function\n"
        << "  -v                  Verbose output\n"
        << "\n"
        << "Interaction derivatives:\n"
        << "  -djdx -djdy -djdz\n"
        << "  -djdeps1 ... -djdeps6\n"
        << "\n"
        << "Numerical expressions support:\n"
        << "  + - * / ^ x exp() sqrt() sin() cos() pi\n"
        << "\n"
        << "Examples:\n"
        << "  " << program << " 23.3 -v\n"
        << "  " << program << " -cylinder 6 20 23.3 -rkky -1.0 0.8\n"
        << "  " << program << " 25 -kaneyoshi 1.0 2.5 1.0\n"
        << "\n";
}

} // namespace makenn

