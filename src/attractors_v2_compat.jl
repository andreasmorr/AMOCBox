# Attractors 2.0.5 upstream ASCM workaround: three undefined `sampler` names
# are corrected to the argument `icsampler`. No package methods/depot are changed.
# Original method: https://github.com/JuliaDynamics/Attractors.jl/blob/v2.0.5/src/continuation/continuation_ascm_generic.jl
# Original complete source SHA256: f9fd18455edab97134f7e2d04986456307af5bdf48e9c3e45c9b95eee9653dd4
# MIT License
#
# Copyright (c) 2022 JuliaDynamics
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in all
# copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.

module AMOCAttractorsV2Compat
using Attractors
using DynamicalSystems
using Attractors: ProgressMeter, PMKWARGS, referenced_dynamical_system,
    reset_mapper!, update_sampler!, resampling_required,
    add_extra_continuation_info!, match_and_generate_output

function amoc_global_continuation(
        ascm::AttractorSeedContinueMatch, pcurve::Vector, icsampler::InitialConditionsSampler;
        show_progress = true,
    )
    Base.pkgversion(Attractors) == v"2.0.5" || error("Review the Attractors continuation workaround before changing package version.")
    progress = ProgressMeter.Progress(
        length(pcurve);
        desc = "Global continuation:", PMKWARGS..., enabled = show_progress
    )
    bmap = ascm.bmap
    prev_attractors = empty(extract_attractors(bmap))
    additional_ics = typeof(current_state(referenced_dynamical_system(bmap)))[]
    # setup output containers
    attractors_cont = typeof(prev_attractors)[]
    quantifiers_cont = []
    other_cont = Dict{String, Any}()
    # Continue loop over all remaining parameters
    for (i, p) in enumerate(pcurve)
        set_parameters!(referenced_dynamical_system(bmap), p)
        reset_mapper!(bmap)
        # Seed initial conditions from previous attractors.
        # Here we utilize the interal keyword `additional_ics` of `basins_fractions`.
        # The seeding process finds attractors with really small basins, and we need
        # to take this into account when creating the basin fractions, otherwise there
        # could be attractor IDs with 0 fractions in the final output (if the small basin
        # attractors are not found from the random sampling)
        # collect seeds
        empty!(additional_ics)
        for att in values(prev_attractors)
            for u0 in ascm.seeding(att)
                push!(additional_ics, u0)
            end
        end
        # and finally call basin fractions; it knows how to do all calculations given the bmap
        fs, labels = basins_fractions_labels(bmap, icsampler; params = p, additional_ics, show_progress, offset = 2)
        update_sampler!(icsampler, labels)
        # Now, check if the sampler requires us to re-sample at the current parameter
        while resampling_required(icsampler)
            fs, labels = basins_fractions_labels(bmap, icsampler; params = p, additional_ics, show_progress, offset = 2)
            # Do more somthing, and then finally update the sampler again
            # update the sampler type, if needed
            update_sampler!(icsampler, labels)
            # TODO: for the future: find a way that the original initial conditions
            # used before the `while` loop, are somehow kept into memory instead
            # of being discarded.
        end
        # All the computations are done, and now we just store the result(s)
        # we don't match attractors here, this happens directly at the end.
        if bmap isa StabilityQuantifiersAccumulator
            quantifiers = finalize_accumulator(bmap)
        else
            quantifiers = fs
        end
        push!(quantifiers_cont, quantifiers)
        # deepcopy is important here as attractor container always referrenced
        prev_attractors = deepcopy(extract_attractors(bmap))
        push!(attractors_cont, prev_attractors)
        # any extras that need to be updated can be done so here:
        add_extra_continuation_info!(other_cont, icsampler)
        # update progress bar
        showvalues = i < length(pcurve) ? [("pcurve index", i + 1)] : []
        ProgressMeter.next!(progress; showvalues)
    end
    # we now do the matching pass
    rmaps = match_sequentially!(
        attractors_cont, ascm.matcher; pcurve, ds = referenced_dynamical_system(bmap)
    )
    # and finally match the rest of the tracked quantities, as well as transform
    # them to the agreed output
    fractions, quantifiers = match_and_generate_output(bmap, quantifiers_cont, rmaps)
    out = GlobalContinuationOutput(attractors_cont, fractions, quantifiers, other_cont, pcurve)
    return out
end

end # module

using .AMOCAttractorsV2Compat: amoc_global_continuation
