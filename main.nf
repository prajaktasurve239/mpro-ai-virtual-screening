process SAY_HELLO {
    input:
    val name

    output:
    stdout

    script:
    """
    echo "Hello, $name!"
    """
}

workflow {
    names_ch = Channel.of('Alice', 'Bob', 'Charlie')
    SAY_HELLO(names_ch)
        .view()
}
