//! STEP transfer and tessellation are performed away from the window thread.
use gensolid_core::{Error, Result};
use gensolid_viewer::import::step::{self, LoadedStep};
use gensolid_viewer::scene::camera::Camera;
use std::{collections::HashSet, path::Path, time::Instant};

pub struct Document {
    pub name: String,
    pub data: LoadedStep,
    pub camera: Camera,
    pub selected: Option<usize>,
    pub hidden: HashSet<usize>,
    pub triangles: usize,
    pub tree: Vec<Row>,
    pub elapsed: f64,
}

pub enum Row {
    Group { name: String, depth: usize },
    Item { index: usize, depth: usize },
}

impl Document {
    pub fn load(path: Option<&Path>) -> Result<Self> {
        let started = Instant::now();
        let (name, data) = if let Some(path) = path {
            let name = path
                .file_name()
                .ok_or_else(|| Error::invalid_argument("missing file name"))?
                .to_string_lossy()
                .into_owned();
            let text =
                std::fs::read_to_string(path).map_err(|e| Error::parse(format!("{name} · {e}")))?;
            (name, step::read(text.trim_start_matches('\u{feff}'))?)
        } else {
            (
                "assembly.step".to_owned(),
                step::read(include_str!("../../../examples/assembly.step"))?,
            )
        };
        let camera = Camera::new(data.scene.bounds);
        let mut tree = Vec::new();
        let mut branch = Vec::new();
        let mut triangles = 0;
        for (index, placement) in data.scene.occurrences.iter().enumerate() {
            let parents = std::iter::once(placement.root).chain(
                placement
                    .path
                    .iter()
                    .take(placement.path.len().saturating_sub(1))
                    .copied(),
            );
            let mut depth = 0;
            for id in parents {
                if branch.get(depth) != Some(&id) {
                    branch.truncate(depth);
                    branch.push(id);
                    let name = data
                        .document
                        .metadata
                        .names
                        .get(&id)
                        .filter(|s| !s.is_empty())
                        .cloned()
                        .unwrap_or_else(|| format!("#{id}"));
                    tree.push(Row::Group { name, depth });
                }
                depth += 1;
            }
            branch.truncate(depth);
            tree.push(Row::Item { index, depth });
            triangles += data.scene.prototypes[placement.prototype]
                .mesh
                .triangles
                .len();
        }
        let elapsed = started.elapsed().as_secs_f64();
        eprintln!(
            "STEP {name}: {} prototypes, {} instances, {triangles} triangles, {elapsed:.3}s",
            data.scene.prototypes.len(),
            data.scene.occurrences.len()
        );
        Ok(Self {
            name,
            data,
            camera,
            selected: None,
            hidden: HashSet::new(),
            triangles,
            tree,
            elapsed,
        })
    }
}
