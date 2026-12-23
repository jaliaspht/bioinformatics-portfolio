process BUNDLE_MANIFEST {
    label 'tools'
    publishDir "${params.outdir}/refs", mode: 'copy'

    input:
    path clinvar_release
    val info

    output:
    path 'bundle.json', emit: json

    script:
    def json = groovy.json.JsonOutput.toJson(info)
    """
    #!/usr/bin/env python3
    import json, datetime
    info = json.loads('''${json}''')
    rel = open('${clinvar_release}').read().strip()
    info['clinvar_release'] = f"{rel[:4]}-{rel[4:6]}-{rel[6:]}"
    info['built'] = datetime.date.today().isoformat()
    json.dump(info, open('bundle.json', 'w'), indent=2)
    """
}
