from pathlib import Path
import yaml
#Trata los directorios como objetos
base_dir=Path("Pipeline")
config={"samples":[]}
#iterdir devuelve objetos de tipo path 
for strategy_dir in base_dir.iterdir():
    if not strategy_dir.is_dir():
        continue
    for fa_dir in strategy_dir.iterdir():
        if not fa_dir.is_dir():
            continue
        for organism_dir in fa_dir.iterdir():
            if not organism_dir.is_dir():
                continue
            for bioproject_dir in organism_dir.iterdir():
                if not bioproject_dir.is_dir():
                    continue
                for treat_dir in bioproject_dir.iterdir():
                    if not treat_dir.is_dir():
                        continue
                    for run_dir in treat_dir.iterdir():
                        if not run_dir.is_dir():
                            continue
                        config["samples"].append({
                            "strategy":strategy_dir.name,
                            "treatment":treat_dir.name,
                            "layout":fa_dir.name,
                            "organism":organism_dir.name,
                            "bioproject":bioproject_dir.name,
                            "run":run_dir.name,
                            "Path":str(run_dir)
                        })
Path("config").mkdir(exist_ok=True)

with open("config/samples_config.yaml", "w") as f:
    yaml.dump(config, f, sort_keys=False)
                