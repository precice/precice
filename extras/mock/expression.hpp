#pragma once

#include <boost/fusion/include/at_c.hpp>
#include <boost/math/constants/constants.hpp>
#include <boost/spirit/home/x3.hpp>

#include <cmath>
#include <functional>
#include <random>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

namespace precice::mock::expression {

struct Variables {
  double x, y, z, t;
  int    i, w;
};

class Expression {
public:
  using Node = std::function<double(const Variables &)>;

  explicit Expression(std::string_view text);

  Expression();

  double operator()(const Variables &variables) const
  {
    return node_(variables);
  }

private:
  Node node_;
};

namespace detail {

namespace x3     = boost::spirit::x3;
namespace fusion = boost::fusion;
using Node       = Expression::Node;

struct generator_tag;
using Generator = std::shared_ptr<std::mt19937>;

// Node builders

template <class Op>
Node makeBinary(Node l, Node r, Op op)
{
  return [l = std::move(l), r = std::move(r), op](const Variables &v) {
    return op(l(v), r(v));
  };
}

inline Node makeConstant(double c)
{
  return [c](const Variables &) { return c; };
}

inline Node makeIdentifier(const std::string &name)
{
  // variables
  if (name == "x")
    return [](const Variables &v) { return v.x; };
  if (name == "y")
    return [](const Variables &v) { return v.y; };
  if (name == "z")
    return [](const Variables &v) { return v.z; };
  if (name == "t")
    return [](const Variables &v) { return v.t; };
  if (name == "w")
    return [](const Variables &v) { return v.w; };
  if (name == "i") {
    return [](const Variables &v) { return static_cast<double>(v.i); };
  }

  // constants
  if (name == "pi")
    return makeConstant(boost::math::constants::pi<double>());
  if (name == "e")
    return makeConstant(boost::math::constants::e<double>());

  throw std::invalid_argument("unknown identifier: " + name);
}

inline Node makeFunction(const std::string &name, std::vector<Node> args, const Generator &dev)
{
  using Fn = double (*)(double);
  static const std::unordered_map<std::string, Fn> unary_functions{
      {"log", +[](double a) { return std::log(a); }},
      {"sqrt", +[](double a) { return std::sqrt(a); }},
      {"abs", +[](double a) { return std::fabs(a); }},
      {"cos", +[](double a) { return std::cos(a); }},
      {"sin", +[](double a) { return std::sin(a); }},
      {"floor", +[](double a) { return std::floor(a); }},
      {"ceil", +[](double a) { return std::ceil(a); }},
  };

  if (name == "pow") {
    if (args.size() != 2) {
      throw std::invalid_argument("pow needs 2 arguments");
    }
    return makeBinary(std::move(args[0]), std::move(args[1]),
                      [](double a, double b) { return std::pow(a, b); });
  }

  if (name == "uni") {
    if (args.size() != 2) {
      throw std::invalid_argument("uni needs 2 arguments");
    }
    return makeBinary(std::move(args[0]), std::move(args[1]),
                      [dev](double a, double b) {
                        return std::uniform_real_distribution{a, b}(*dev);
                      });
  }

  const auto it = unary_functions.find(name);
  if (it == unary_functions.end()) {
    throw std::invalid_argument("unknown function: " + name);
  }
  if (args.size() != 1) {
    throw std::invalid_argument(name + " needs 1 argument");
  }
  const Fn f = it->second;
  return [f, a = std::move(args[0])](const Variables &v) { return f(a(v)); };
}

// Semantic actions

const auto assign = [](auto &ctx) {
  x3::_val(ctx) = std::move(x3::_attr(ctx));
};

template <class Op>
auto binaryAction(Op op)
{
  return [op](auto &ctx) {
    x3::_val(ctx) = makeBinary(std::move(x3::_val(ctx)),
                               std::move(x3::_attr(ctx)), op);
  };
}

const auto negate = [](auto &ctx) {
  x3::_val(ctx) = [a = std::move(x3::_attr(ctx))](const Variables &v) {
    return -a(v);
  };
};

const auto numberAction = [](auto &ctx) {
  x3::_val(ctx) = makeConstant(x3::_attr(ctx));
};

const auto identifierAction = [](auto &ctx) {
  x3::_val(ctx) = makeIdentifier(x3::_attr(ctx));
};

const auto callAction = [](auto &ctx) {
  x3::_val(ctx) = makeFunction(fusion::at_c<0>(x3::_attr(ctx)),
                               std::move(fusion::at_c<1>(x3::_attr(ctx))),
                               x3::get<generator_tag>(ctx));
};

// Grammar

struct RealPolicies : x3::real_policies<double> {
  template <typename It, typename A>
  static bool parse_nan(It &, It const &, A &)
  {
    return false;
  }
  template <typename It, typename A>
  static bool parse_inf(It &, It const &, A &)
  {
    return false;
  }
};

const x3::real_parser<double, RealPolicies> real_number{};

struct identifier_class;
struct expression_class;
struct term_class;
struct unary_class;
struct power_class;
struct primary_class;

const x3::rule<identifier_class, std::string> identifier = "identifier";
const x3::rule<expression_class, Node>        expression = "expression";
const x3::rule<term_class, Node>              term       = "term";
const x3::rule<unary_class, Node>             unary      = "unary";
const x3::rule<power_class, Node>             power      = "power";
const x3::rule<primary_class, Node>           primary    = "primary";

const auto identifier_def =
    x3::raw[x3::lexeme[x3::alpha >> *(x3::alnum | x3::char_('_'))]];

const auto expression_def =
    term[assign] >> *(('+' >> term[binaryAction(std::plus<>{})]) |
                      ('-' >> term[binaryAction(std::minus<>{})]));

const auto term_def =
    unary[assign] >> *(('*' >> unary[binaryAction(std::multiplies<>{})]) |
                       ('/' >> unary[binaryAction(std::divides<>{})]));

const auto unary_def =
    ('-' >> unary[negate]) | ('+' >> unary[assign]) | power[assign];

const auto power_def =
    primary[assign] >>
    -('^' >> unary[binaryAction([](double a, double b) {
        return std::pow(a, b);
      })]);

const auto primary_def =
    (identifier >> '(' >> (expression % ',') >> ')')[callAction] |
    real_number[numberAction] | identifier[identifierAction] |
    ('(' >> expression[assign] >> ')');

BOOST_SPIRIT_DEFINE(identifier, expression, term, unary, power, primary)

} // namespace detail

inline Expression::Expression()
{
  node_ = detail::makeConstant(0);
}

inline Expression::Expression(std::string_view text)
{
  auto          first     = text.begin();
  const auto    last      = text.end();
  constexpr int fixedSeed = 1234;
  const auto    device    = std::make_shared<std::mt19937>(fixedSeed);
  const auto    parser    = detail::x3::with<detail::generator_tag>(device)[detail::expression];
  const bool    ok        = detail::x3::phrase_parse(first, last, parser, detail::x3::space, node_);
  if (!ok || first != last) {
    throw std::invalid_argument("parse error at position " +
                                std::to_string(first - text.begin()));
  }
}

} // namespace precice::mock::expression
