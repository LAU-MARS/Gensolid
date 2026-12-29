//! Inspect the unit-aware document reader. The first argument is a path,
//! followed by optional decimal root, product, representation or item IDs.
use gensolid_step::{StepOptions, StepReader};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1);
    let path = args
        .next()
        .ok_or("usage: step_reader <file.step> [root ID ...]")?;
    let selection = args
        .map(|s| s.parse::<u32>())
        .collect::<Result<Vec<_>, _>>()?;
    let text = std::fs::read_to_string(path)?;
    let reader = StepReader::new(&text, StepOptions::default())?;
    println!(
        "roots={:?} products={}",
        reader.assembly().roots,
        reader.assembly().products.len()
    );
    let doc = reader.transfer(&selection)?;
    println!(
        "checked={} occurrences={} source_ids={} vertex_loops={} repairs={}",
        doc.bodies.len(),
        doc.assembly.occurrences.len(),
        doc.sources.len(),
        doc.vertex_loops.len(),
        doc.repairs.len()
    );
    for (item, body) in &doc.bodies {
        println!(
            "#{item} {:?} faces={} edges={} vertices={}",
            doc.model.body(*body)?.kind,
            doc.model.body_faces(*body)?.len(),
            doc.model.body_edges(*body)?.len(),
            doc.model.body_vertices(*body)?.len()
        );
    }
    Ok(())
}
