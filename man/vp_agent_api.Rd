\name{vp_capabilities}
\alias{vp_capabilities}
\alias{vp_input_profiles}
\alias{vp_template_contract}
\title{Inspect Agent-Facing volcanoplus Contracts}
\usage{
vp_capabilities()

vp_input_profiles()

vp_template_contract(template = NULL)
}
\arguments{
\item{template}{Optional stable template ID. \code{NULL} returns all contracts.}
}
\value{
\code{vp_capabilities()} returns a machine-readable package capability list.
\code{vp_input_profiles()} returns the supported semantic input shape.
\code{vp_template_contract()} returns named per-template contract objects.
}
\description{
Exposes discovery, input-profile, parameter, output-format, and template
semantics for Agents and platform wrappers.
}
