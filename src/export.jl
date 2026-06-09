function serializable_summary(nt::NamedTuple)
    return Dict(string(k) => getproperty(nt, k) for k in propertynames(nt))
end

function export_prep_result(result::PrepResult, path::AbstractString)
    mkpath(path)
    artifact = joinpath(path, "prep_result.jls")
    metadata = joinpath(path, "metadata.toml")
    Serialization.serialize(artifact, result)
    data = Dict(
        "summary" => serializable_summary(result.summary),
        "model" => Dict(
            "n_electrons" => result.model.n_electrons,
            "U" => result.model.U,
            "J" => result.model.J,
            "lambda_soc" => result.model.lambda_soc,
            "crystal_fields" => collect(result.model.crystal_fields),
            "soc_sign" => result.model.soc_sign,
        ),
    )
    open(metadata, "w") do io
        TOML.print(io, data)
    end
    return (artifact=artifact, metadata=metadata)
end

load_prep_result(path::AbstractString) =
    Serialization.deserialize(isdir(path) ? joinpath(path, "prep_result.jls") : path)
